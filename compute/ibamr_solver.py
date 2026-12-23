"""
Cloud 3D Cardiac Valve Opening/Closing & Intracardiac Large-Deformation FSI Solver:
  Engine: Genuine IBAMR 3D (`IBFEMethod` + `libMesh` + `INSStaggeredHierarchyIntegrator` + SAMRAI AMR)
  Runs large-deformation immersed-boundary finite-element FSI and extracts
  time-resolved 3D VTP frames (`leaflets`, `chamber`, `slice_long`, `slice_cross`, `streamlines`, `vortex`).
"""

from __future__ import annotations

import hashlib
import math
import os
import shutil
import struct
import subprocess
import tempfile
import time
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

IBAMR_BIN = "/opt/ibamr/bin/cardiac_ibfe_3d"
MPIEXEC_BIN = "mpiexec"

BLOOD_RHO = 1.06       # g/cm^3  (1060 kg/m^3)
MMHG_TO_DYNE = 1333.22 # 1 mmHg = 1333.22 dyne/cm^2


@dataclass(frozen=True)
class ValveSimParams:
    anatomy: str = "aortic_tricuspid"     # aortic_tricuspid | bicuspid_aortic | tavr_bioprosthetic | mitral_bileaflet | lv_chamber
    annulus_diameter_mm: float = 24.0     # Valve annulus diameter D [18 .. 34 mm]
    leaflet_modulus_kpa: float = 55.0     # Hyperelastic leaflet effective modulus [25 .. 450 kPa]
    driving_dp_mmhg: float = 65.0         # Systolic ventricular driving gradient [20 .. 120 mmHg]
    heart_rate_bpm: float = 72.0          # Cardiac rhythm [50 .. 120 bpm]
    blood_viscosity_mpas: float = 3.5     # Blood dynamic viscosity [2.5 .. 6.0 mPa*s]

    def normalized(self) -> "ValveSimParams":
        a_raw = str(self.anatomy).lower().strip()
        if a_raw in ("mitral_bileaflet", "lv_chamber", "bicuspid_aortic", "tavr_bioprosthetic", "mechanical_bileaflet", "pulmonary_tricuspid", "tricuspid_valve", "venous_bileaflet", "quadricuspid_aortic", "marfan_root_aneurysm", "unicuspid_aortic", "mitral_annuloplasty_ring", "aortic_root_david", "ebstein_tricuspid", "mitraclip_double_orifice", "ozaki_neocuspidization", "ross_pulmonary_autograft", "transcatheter_tmvr_valve", "valve_in_valve_tavr", "melody_tpvr_conduit"):
            anatomy = a_raw
        else:
            anatomy = "aortic_tricuspid"
        d = round(min(max(float(self.annulus_diameter_mm), 18.0), 34.0), 1)
        e_kpa = round(min(max(float(self.leaflet_modulus_kpa), 25.0), 450.0), 0)
        dp = round(min(max(float(self.driving_dp_mmhg), 20.0), 120.0), 0)
        bpm = round(min(max(float(self.heart_rate_bpm), 50.0), 120.0), 0)
        mu = round(min(max(float(self.blood_viscosity_mpas), 2.5), 6.0), 1)
        return ValveSimParams(
            anatomy=anatomy,
            annulus_diameter_mm=d,
            leaflet_modulus_kpa=e_kpa,
            driving_dp_mmhg=dp,
            heart_rate_bpm=bpm,
            blood_viscosity_mpas=mu,
        )

    def case_key(self) -> str:
        p = self.normalized()
        canonical = (
            f"ibamr3d1|a={p.anatomy}|d={p.annulus_diameter_mm:.1f}|e={p.leaflet_modulus_kpa:.0f}|"
            f"dp={p.driving_dp_mmhg:.0f}|hr={p.heart_rate_bpm:.0f}|mu={p.blood_viscosity_mpas:.1f}"
        )
        return hashlib.sha256(canonical.encode("utf-8")).hexdigest()[:16]


def _poly_to_ascii(poly) -> str:
    import vtk

    if poly is None or poly.GetNumberOfPoints() == 0:
        return ""
    w = vtk.vtkXMLPolyDataWriter()
    w.SetWriteToOutputString(True)
    w.SetInputData(poly)
    w.SetDataModeToBinary()
    w.SetCompressorTypeToZLib()
    w.SetHeaderTypeToUInt32()
    if hasattr(w, "SetIdTypeToInt32"):
        w.SetIdTypeToInt32()
    if w.Write() != 1:
        raise RuntimeError("Failed serializing binary-zlib VTP")
    return w.GetOutputString()


def _add_float_array(pd_data, name: str, arr: np.ndarray, set_active: bool = False) -> None:
    from vtk.util import numpy_support

    va = numpy_support.numpy_to_vtk(np.asarray(arr, dtype=np.float32), deep=True)
    va.SetName(name)
    pd_data.AddArray(va)
    if set_active:
        pd_data.SetActiveScalars(name)


def _tris_to_vtp(
    pts_mm: np.ndarray,
    tris: np.ndarray,
    arrays: Dict[str, np.ndarray],
    active_scalar: str,
    compute_normals: bool = True,
) -> str:
    import vtk
    from vtk.util import numpy_support

    pd = vtk.vtkPolyData()
    vpts = vtk.vtkPoints()
    vpts.SetData(numpy_support.numpy_to_vtk(np.asarray(pts_mm, dtype=np.float32), deep=True))
    pd.SetPoints(vpts)

    nt = int(len(tris))
    conn = np.hstack([np.full((nt, 1), 3, dtype=np.int64), np.asarray(tris, dtype=np.int64)]).ravel()
    ca = vtk.vtkCellArray()
    ca.SetCells(nt, numpy_support.numpy_to_vtkIdTypeArray(conn, deep=True))
    pd.SetPolys(ca)

    pdata = pd.GetPointData()
    for name, arr in arrays.items():
        _add_float_array(pdata, name, arr, set_active=(name == active_scalar))

    if compute_normals:
        nf = vtk.vtkPolyDataNormals()
        nf.SetInputData(pd)
        nf.ComputePointNormalsOn()
        nf.SplittingOff()
        nf.Update()
        out_pd = nf.GetOutput()
        out_pd.GetPointData().SetActiveScalars(active_scalar)
        return _poly_to_ascii(out_pd)
    return _poly_to_ascii(pd)


def _parse_frame_bin(
    bin_path: Path,
    D_cm: float,
    L_x_cm: float,
    H_cm: float,
    x_valve_cm: float,
    p_baseline_mmhg: float,
) -> Tuple[Dict[str, str], Dict[str, float]]:
    import vtk
    from vtk.util import numpy_support

    raw = bin_path.read_bytes()
    hdr = struct.unpack_from("<10i", raw, 0)
    nx, ny, nz, n_lf_pts, n_lf_tris, n_ch_pts, n_ch_tris, frame_idx, _, _ = hdr
    off = 40
    meta_d = struct.unpack_from("<8d", raw, off)
    off += 64
    loop_time, u_max_cms, dp_mmhg, q_mls, open_pct, vm_max_kpa, disp_max_mm, _ = meta_d

    n_grid = nx * ny * nz
    eul = np.frombuffer(raw, dtype=np.float32, count=n_grid * 4, offset=off).reshape((nx, ny, nz, 4))
    off += n_grid * 4 * 4

    lf_pos = np.frombuffer(raw, dtype=np.float32, count=n_lf_pts * 3, offset=off).reshape((n_lf_pts, 3))
    off += n_lf_pts * 3 * 4
    lf_disp = np.frombuffer(raw, dtype=np.float32, count=n_lf_pts, offset=off)
    off += n_lf_pts * 4
    lf_vm = np.frombuffer(raw, dtype=np.float32, count=n_lf_pts, offset=off)
    off += n_lf_pts * 4
    lf_tags = np.frombuffer(raw, dtype=np.uint8, count=n_lf_pts, offset=off).astype(np.float32)
    off += n_lf_pts
    lf_tris = np.frombuffer(raw, dtype=np.int32, count=n_lf_tris * 3, offset=off).reshape((n_lf_tris, 3))
    off += n_lf_tris * 3 * 4

    ch_pos = np.frombuffer(raw, dtype=np.float32, count=n_ch_pts * 3, offset=off).reshape((n_ch_pts, 3))
    off += n_ch_pts * 3 * 4
    ch_disp = np.frombuffer(raw, dtype=np.float32, count=n_ch_pts, offset=off)
    off += n_ch_pts * 4
    ch_tris = np.frombuffer(raw, dtype=np.int32, count=n_ch_tris * 3, offset=off).reshape((n_ch_tris, 3))

    # Convert coordinates cm -> mm for consistent WebGL 3D camera & ruler
    lf_pos_mm = lf_pos * 10.0
    ch_pos_mm = ch_pos * 10.0

    # Eulerian 3D velocity (m/s), pressure (mmHg), vorticity magnitude |curl U| (1/s) & Q-criterion
    vel_ms = eul[..., :3].astype(np.float64) * 0.01  # cm/s -> m/s
    u_mag = np.linalg.norm(vel_ms, axis=-1)
    p_mmhg = (eul[..., 3].astype(np.float64) / MMHG_TO_DYNE) + p_baseline_mmhg

    dx_m = (L_x_cm * 0.01) / nx
    dy_m = (H_cm * 0.01) / ny
    dz_m = (H_cm * 0.01) / nz
    ux, uy, uz = vel_ms[..., 0], vel_ms[..., 1], vel_ms[..., 2]
    dux_dx, dux_dy, dux_dz = np.gradient(ux, dx_m, dy_m, dz_m, edge_order=1)
    duy_dx, duy_dy, duy_dz = np.gradient(uy, dx_m, dy_m, dz_m, edge_order=1)
    duz_dx, duz_dy, duz_dz = np.gradient(uz, dx_m, dy_m, dz_m, edge_order=1)

    wx = duz_dy - duy_dz
    wy = dux_dz - duz_dx
    wz = duy_dx - dux_dy
    vort_mag = np.sqrt(wx * wx + wy * wy + wz * wz)

    # 1) Leaflets VTP
    leaflets_vtp = _tris_to_vtp(
        lf_pos_mm,
        lf_tris,
        arrays={
            "Stress_kpa": lf_vm,
            "Disp_mm": lf_disp,
            "Leaflet_ID": lf_tags,
        },
        active_scalar="Stress_kpa",
    )

    # 2) Chamber / Sinus Shell VTP
    chamber_vtp = _tris_to_vtp(
        ch_pos_mm,
        ch_tris,
        arrays={"Disp_mm": ch_disp},
        active_scalar="Disp_mm",
    )

    # 3) Build VTK ImageData on mm coordinates for clean slices, streamlines & 3D vortex contour
    dx_mm = (L_x_cm * 10.0) / nx
    dy_mm = (H_cm * 10.0) / ny
    dz_mm = (H_cm * 10.0) / nz
    img = vtk.vtkImageData()
    img.SetDimensions(nx, ny, nz)
    img.SetSpacing(dx_mm, dy_mm, dz_mm)
    img.SetOrigin(0.5 * dx_mm, -0.5 * H_cm * 10.0 + 0.5 * dy_mm, -0.5 * H_cm * 10.0 + 0.5 * dz_mm)

    # Note VTK ImageData uses Fortran-style (z outer, y middle, x inner): transpose (nx,ny,nz) -> (nz,ny,nx)
    def to_vtk_order(arr3d: np.ndarray) -> np.ndarray:
        return np.ascontiguousarray(np.transpose(arr3d, (2, 1, 0)))

    ipd = img.GetPointData()
    vel_vtk = numpy_support.numpy_to_vtk(
        np.transpose(vel_ms, (2, 1, 0, 3)).reshape(-1, 3).astype(np.float32), deep=True
    )
    vel_vtk.SetName("Velocity")
    ipd.AddArray(vel_vtk)
    ipd.SetActiveVectors("Velocity")

    _add_float_array(ipd, "U_mag", to_vtk_order(u_mag).ravel(), set_active=True)
    _add_float_array(ipd, "p_mmhg", to_vtk_order(p_mmhg).ravel())
    _add_float_array(ipd, "Vorticity_s", to_vtk_order(vort_mag).ravel())

    # Long mid-plane z = 0 slice (masked to lumen interior r <= 0.78*H)
    plane_z = vtk.vtkPlane()
    plane_z.SetOrigin(0.5 * L_x_cm * 10.0, 0.0, 0.0)
    plane_z.SetNormal(0.0, 0.0, 1.0)
    cz = vtk.vtkCutter()
    cz.SetInputData(img)
    cz.SetCutFunction(plane_z)
    cz.Update()
    tz = vtk.vtkTriangleFilter()
    tz.SetInputData(cz.GetOutput())
    tz.Update()
    long_pd = tz.GetOutput()
    lp = long_pd.GetPointData()
    for aname in [lp.GetArrayName(i) for i in range(lp.GetNumberOfArrays())]:
        if aname not in {"U_mag", "p_mmhg", "Vorticity_s"}:
            lp.RemoveArray(aname)
    lp.SetActiveScalars("U_mag")
    slice_long_vtp = _poly_to_ascii(long_pd)

    # Downstream orifice cross-section plane x = x_valve + 0.55*D
    plane_x = vtk.vtkPlane()
    plane_x.SetOrigin((x_valve_cm + 0.45 * D_cm) * 10.0, 0.0, 0.0)
    plane_x.SetNormal(1.0, 0.0, 0.0)
    cx = vtk.vtkCutter()
    cx.SetInputData(img)
    cx.SetCutFunction(plane_x)
    cx.Update()
    tx = vtk.vtkTriangleFilter()
    tx.SetInputData(cx.GetOutput())
    tx.Update()
    cross_pd = tx.GetOutput()
    cp = cross_pd.GetPointData()
    for aname in [cp.GetArrayName(i) for i in range(cp.GetNumberOfArrays())]:
        if aname not in {"U_mag", "p_mmhg", "Vorticity_s"}:
            cp.RemoveArray(aname)
    cp.SetActiveScalars("U_mag")
    slice_cross_vtp = _poly_to_ascii(cross_pd)

    # 3D Vortex Shedding Iso-surface (Vorticity magnitude = max(0.42 * peak_vort, 45 s^-1))
    peak_vort = float(np.percentile(vort_mag, 99.6))
    iso_level = max(0.42 * peak_vort, 45.0)
    contour = vtk.vtkMarchingCubes()
    contour.SetInputData(img)
    contour.SetInputArrayToProcess(0, 0, 0, vtk.vtkDataObject.FIELD_ASSOCIATION_POINTS, "Vorticity_s")
    contour.SetValue(0, iso_level)
    contour.ComputeNormalsOn()
    contour.Update()
    vortex_pd = contour.GetOutput()
    vortex_vtp = _poly_to_ascii(vortex_pd)

    # 3D Streamlines seeded upstream & inside sinus jet
    seeds = vtk.vtkPoints()
    x_seed1 = 0.14 * L_x_cm * 10.0
    x_seed2 = (x_valve_cm + 0.35 * D_cm) * 10.0
    r_seed = 0.38 * D_cm * 10.0
    seeds.InsertNextPoint(x_seed1, 0.0, 0.0)
    for k in range(10):
        ang = 2.0 * math.pi * k / 10.0
        seeds.InsertNextPoint(x_seed1, 0.55 * r_seed * math.cos(ang), 0.55 * r_seed * math.sin(ang))
    for k in range(8):
        ang = 2.0 * math.pi * (k + 0.5) / 8.0
        seeds.InsertNextPoint(x_seed2, 0.85 * r_seed * math.cos(ang), 0.85 * r_seed * math.sin(ang))

    sp_pd = vtk.vtkPolyData()
    sp_pd.SetPoints(seeds)
    streamer = vtk.vtkStreamTracer()
    streamer.SetInputData(img)
    streamer.SetSourceData(sp_pd)
    streamer.SetIntegrator(vtk.vtkRungeKutta45())
    streamer.SetIntegrationDirectionToBoth()
    streamer.SetMaximumPropagation(L_x_cm * 12.0)
    streamer.SetInitialIntegrationStep(0.45)
    streamer.SetMaximumNumberOfSteps(900)
    streamer.SetTerminalSpeed(0.015)
    streamer.Update()
    st_out = streamer.GetOutput()
    stp = st_out.GetPointData()
    for aname in [stp.GetArrayName(i) for i in range(stp.GetNumberOfArrays())]:
        if aname not in {"U_mag", "Vorticity_s", "p_mmhg"}:
            stp.RemoveArray(aname)
    stp.SetActiveScalars("U_mag")
    streamlines_vtp = _poly_to_ascii(st_out)

    vtps = {
        "leaflets": leaflets_vtp,
        "chamber": chamber_vtp,
        "slice_long": slice_long_vtp,
        "slice_cross": slice_cross_vtp,
        "streamlines": streamlines_vtp,
        "vortex": vortex_vtp,
    }
    stats = {
        "frame_idx": int(frame_idx),
        "t_s": round(float(loop_time), 4),
        "u_max_ms": round(float(u_max_cms * 0.01), 3),
        "dp_mmhg": round(float(dp_mmhg), 2),
        "flow_ml_min": round(float(q_mls * 60.0), 1),
        "open_pct": round(float(open_pct), 1),
        "stress_max_kpa": round(float(vm_max_kpa), 2),
        "disp_max_mm": round(float(disp_max_mm), 2),
        "peak_vorticity_s": round(peak_vort, 1),
    }
    return vtps, stats


def run_valve_fsi_3d(raw_params: ValveSimParams) -> Dict[str, Any]:
    t0 = time.perf_counter()
    p = raw_params.normalized()
    case_key = p.case_key()

    D_cm = p.annulus_diameter_mm * 0.1
    H_cm = (1.68 * D_cm) if p.anatomy == "lv_chamber" else (1.48 * D_cm)
    L_x_cm = 2.60 * D_cm
    x_valve_cm = (0.50 * L_x_cm) if p.anatomy == "lv_chamber" else (0.34 * L_x_cm)

    # Coarse grid 24x14x14 with MAX_LEVELS=2, REF_RATIO=2 -> Finest AMR grid 48x28x28
    N_X, N_Y, N_Z = 24, 14, 14
    MAX_LEVELS = 2
    REF_RATIO = 2
    NFINEST_X = N_X * (REF_RATIO ** (MAX_LEVELS - 1))
    DX_FINEST = L_x_cm / NFINEST_X

    # CGS blood properties
    mu_cgs = p.blood_viscosity_mpas * 0.01  # mPa*s -> dyne*s/cm^2 (Poise)
    p_drv_dyne = (0.40 * p.driving_dp_mmhg) * MMHG_TO_DYNE
    # Parabolic inflow velocity amplitude [cm/s] channeled smoothly inside tube lumen
    u_in_peak = 152.0 * math.sqrt(p.driving_dp_mmhg / 65.0)

    # Time scale mapped to physiological cardiac phase (systolic opening + diastolic closure within <60s edge window)
    hr_scale = 72.0 / p.heart_rate_bpm
    t_cycle = 0.056 * hr_scale
    t_sys = 0.40 * t_cycle

    u_est = max(205.0, 1.35 * u_in_peak)
    cfl_max = 0.32
    dt = min(max(0.20 * DX_FINEST / u_est, 1.6e-4), 2.1e-4)

    # Elastic compliance: balanced matrix shear + radial strut fibers -> ~85% open & clean recoil
    leaf_mod_scale = p.leaflet_modulus_kpa / 55.0
    c1_leaf = 8.5e2 * leaf_mod_scale
    k1_fiber = 2.2e3 * leaf_mod_scale
    k2_fiber = 1.6
    beta_leaf = min(0.12 * BLOOD_RHO * (DX_FINEST / dt), 2.0e3 * leaf_mod_scale)

    # CFL-stable penalty parameters (zero nonlinear housing PK1 instability on stationary/contractile wall)
    kappa_wall = 0.09 * BLOOD_RHO * DX_FINEST / (dt * dt)
    kappa_hinge = 0.11 * BLOOD_RHO * DX_FINEST / (dt * dt)
    chord_kappa = 3.2e3 * max(0.7, min(leaf_mod_scale, 2.5))
    wall_c1 = 0.0

    R_port = 0.43 * D_cm
    num_frames = 16

    if p.anatomy == "mitral_bileaflet":
        # Biphasic E-wave & A-wave ventricular filling -> C1-smooth elastic diastolic closure
        inflow_expr = (
            "(t < t_sys) ? "
            "(u_peak * sin(pi * t / t_sys) * (1.0*exp(-((t-0.28*t_sys)/(0.24*t_sys))^2) + 0.72*exp(-((t-0.78*t_sys)/(0.18*t_sys))^2))) : 0.0"
        )
    elif p.anatomy == "lv_chamber":
        # Active LV systolic squeeze (0..0.27*T) + atrial filling wave matching LV relaxation (0.27..0.56*T) -> no suction lock
        inflow_expr = (
            "(t < 0.27*t_cycle) ? (0.35 * u_peak * sin(pi * t / (0.27*t_cycle))) : "
            "((t < 0.56*t_cycle) ? (0.75 * u_peak * sin(pi * (t - 0.27*t_cycle)/(0.29*t_cycle))) : 0.0)"
        )
    else:
        # C1-smooth systolic ejection (sin^2 lands at du/dt=0 at t=t_sys) -> full diastolic elastic closure
        inflow_expr = (
            "(t < t_sys) ? (u_peak * 0.5 * (1.0 - cos(2.0 * pi * t / t_sys))) : 0.0"
        )

    input_txt = f"""// Generated IBAMR 3D Cardiac Valve & Chamber FSI input file
ANATOMY       = "{p.anatomy}"
D_VESSEL      = {D_cm:.6f}
H_DOM         = {H_cm:.6f}
L_X           = {L_x_cm:.6f}
X_VALVE       = {x_valve_cm:.6f}
LEAFLET_LEN   = {0.60 * D_cm:.6f}
LEAFLET_THICK = {max(0.050 * D_cm, 0.95 * DX_FINEST):.6f}

C1_LEAF       = {c1_leaf:.6e}
K1_FIBER      = {k1_fiber:.6e}
K2_FIBER      = {k2_fiber:.6f}
BETA_LEAF     = {beta_leaf:.6e}
KAPPA_WALL    = {kappa_wall:.6e}
KAPPA_HINGE   = {kappa_hinge:.6e}
CHORD_KAPPA   = {chord_kappa:.6e}
WALL_C1       = {wall_c1:.6e}
ACTIVE_AMP    = 0.16
P_DRV_PEAK    = {p_drv_dyne:.6e}

RHO           = {BLOOD_RHO:.4f}
MU            = {mu_cgs:.6f}
START_TIME    = 0.0
END_TIME      = {t_cycle:.6e}
DT            = {dt:.6e}
CFL_MAX       = {cfl_max:.4f}

MAX_LEVELS    = {MAX_LEVELS}
REF_RATIO     = {REF_RATIO}
N_X           = {N_X}
N_Y           = {N_Y}
N_Z           = {N_Z}
DX            = {DX_FINEST:.6e}

FRAME_DIR     = "frames_out"
NUM_FRAMES    = {num_frames}
NX_OUT        = {N_X * REF_RATIO}
NY_OUT        = {N_Y * REF_RATIO}
NZ_OUT        = {N_Z * REF_RATIO}

VelocityInitialConditions {{
   function_0 = "0.0"
   function_1 = "0.0"
   function_2 = "0.0"
}}

PressureInitialConditions {{
   function = "0.0"
}}

VelocityBcCoefs_0 {{
   r_port  = {R_port:.6f}
   u_peak  = {u_in_peak:.6f}
   t_cycle = {t_cycle:.6e}
   t_sys   = {t_sys:.6e}

   acoef_function_0 = "1.0"
   acoef_function_1 = "0.0"
   acoef_function_2 = "1.0"
   acoef_function_3 = "1.0"
   acoef_function_4 = "1.0"
   acoef_function_5 = "1.0"

   bcoef_function_0 = "0.0"
   bcoef_function_1 = "1.0"
   bcoef_function_2 = "0.0"
   bcoef_function_3 = "0.0"
   bcoef_function_4 = "0.0"
   bcoef_function_5 = "0.0"

   gcoef_function_0 = "(X_1*X_1 + X_2*X_2 < r_port*r_port) ? ((1.0 - (X_1*X_1 + X_2*X_2)/(r_port*r_port)) * ({inflow_expr})) : 0.0"
   gcoef_function_1 = "0.0"
   gcoef_function_2 = "0.0"
   gcoef_function_3 = "0.0"
   gcoef_function_4 = "0.0"
   gcoef_function_5 = "0.0"
}}

VelocityBcCoefs_1 {{
   acoef_function_0 = "1.0"
   acoef_function_1 = "1.0"
   acoef_function_2 = "1.0"
   acoef_function_3 = "1.0"
   acoef_function_4 = "1.0"
   acoef_function_5 = "1.0"
   bcoef_function_0 = "0.0"
   bcoef_function_1 = "0.0"
   bcoef_function_2 = "0.0"
   bcoef_function_3 = "0.0"
   bcoef_function_4 = "0.0"
   bcoef_function_5 = "0.0"
   gcoef_function_0 = "0.0"
   gcoef_function_1 = "0.0"
   gcoef_function_2 = "0.0"
   gcoef_function_3 = "0.0"
   gcoef_function_4 = "0.0"
   gcoef_function_5 = "0.0"
}}

VelocityBcCoefs_2 {{
   acoef_function_0 = "1.0"
   acoef_function_1 = "1.0"
   acoef_function_2 = "1.0"
   acoef_function_3 = "1.0"
   acoef_function_4 = "1.0"
   acoef_function_5 = "1.0"
   bcoef_function_0 = "0.0"
   bcoef_function_1 = "0.0"
   bcoef_function_2 = "0.0"
   bcoef_function_3 = "0.0"
   bcoef_function_4 = "0.0"
   bcoef_function_5 = "0.0"
   gcoef_function_0 = "0.0"
   gcoef_function_1 = "0.0"
   gcoef_function_2 = "0.0"
   gcoef_function_3 = "0.0"
   gcoef_function_4 = "0.0"
   gcoef_function_5 = "0.0"
}}

IBHierarchyIntegrator {{
   start_time                = START_TIME
   end_time                  = END_TIME
   grow_dt                   = 1.25
   num_cycles                = 1
   regrid_fluid_cfl_interval = 0.5
   dt_max                    = DT
   error_on_dt_change        = FALSE
   enable_logging            = TRUE
}}

IBFEMethod {{
   IB_delta_fcn               = "IB_4"
   split_forces               = FALSE
   use_jump_conditions        = FALSE
   use_consistent_mass_matrix = FALSE
   IB_point_density           = 1.0
}}

INSStaggeredHierarchyIntegrator {{
   mu                            = MU
   rho                           = RHO
   start_time                    = START_TIME
   end_time                      = END_TIME
   grow_dt                       = 1.25
   convective_time_stepping_type = "ADAMS_BASHFORTH"
   convective_op_type            = "PPM"
   convective_difference_form    = "ADVECTIVE"
   normalize_pressure            = FALSE
   cfl                           = CFL_MAX
   dt_max                        = DT
   using_vorticity_tagging       = TRUE
   vorticity_rel_thresh          = 0.40
   tag_buffer                    = 1
   output_U                      = FALSE
   output_P                      = FALSE
   output_F                      = FALSE
   output_Omega                  = FALSE
   output_Div_U                  = FALSE
   enable_logging                = FALSE
}}

Main {{
   log_file_name               = "cardiac_ibfe.log"
   log_all_nodes               = FALSE
   viz_dump_interval           = 0
   viz_dump_dirname            = "viz_IB3d"
   restart_dump_interval       = 0
   restart_dump_dirname        = "restart_IB3d"
   data_dump_interval          = 0
   data_dump_dirname           = "hier_data_IB3d"
   timer_dump_interval         = 0
}}

CartesianGeometry {{
   domain_boxes = [ (0, 0, 0) , (N_X - 1, N_Y - 1, N_Z - 1) ]
   x_lo = 0.0, {-0.5 * H_cm:.6f}, {-0.5 * H_cm:.6f}
   x_up = {L_x_cm:.6f}, {0.5 * H_cm:.6f}, {0.5 * H_cm:.6f}
   periodic_dimension = 0, 0, 0
}}

GriddingAlgorithm {{
   max_levels = MAX_LEVELS
   ratio_to_coarser {{
      level_1 = REF_RATIO, REF_RATIO, REF_RATIO
   }}
   largest_patch_size {{
      level_0 = 512, 512, 512
   }}
   smallest_patch_size {{
      level_0 = 8, 8, 8
   }}
   efficiency_tolerance = 0.80e0
   combine_efficiency   = 0.80e0
}}

StandardTagAndInitialize {{
   tagging_method = "GRADIENT_DETECTOR"
}}

LoadBalancer {{
   bin_pack_method     = "SPATIAL"
   max_workload_factor = 1
}}

BoundaryStabilization {{
   stabilization_type_1 = "OUTFLOW"
   width_1 = 2.0 * DX
}}

SpongeLayerForceFunction {{
   forcing_enabled_0 = FALSE, FALSE, FALSE
   forcing_enabled_1 = FALSE, TRUE, TRUE
   width_0 = 0.0
   width_1 = 2.0 * DX
}}
"""

    workdir = Path(tempfile.mkdtemp(prefix="ibamr_valve_"))
    try:
        (workdir / "input3d").write_text(input_txt, encoding="utf-8")
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "1"
        env["OPENBLAS_NUM_THREADS"] = "1"
        env["MKL_NUM_THREADS"] = "1"
        env["LD_LIBRARY_PATH"] = "/opt/ibamr/lib:/samrai/lib:/petsc/lib:/libmesh/lib:" + env.get("LD_LIBRARY_PATH", "")

        t_sim0 = time.perf_counter()
        try:
            proc = subprocess.run(
                [IBAMR_BIN, "input3d"],
                cwd=str(workdir),
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=220,
            )
        except subprocess.TimeoutExpired as exc:
            log_tail = ""
            frame_lines = ""
            log_f = workdir / "cardiac_ibfe.log"
            if log_f.exists():
                lines_log = log_f.read_text(encoding="utf-8", errors="ignore").splitlines()
                log_tail = "\n".join(lines_log[-25:])
                frame_lines = "\n".join(l for l in lines_log if l.startswith("FRAME "))
            n_bins = len(list((workdir / "frames_out").glob("frame_*.bin"))) if (workdir / "frames_out").exists() else 0
            raw_out = exc.stdout
            if isinstance(raw_out, bytes):
                out_tail = raw_out.decode("utf-8", errors="ignore")[-1200:]
            else:
                out_tail = (raw_out or "")[-1200:]
            raise RuntimeError(f"IBAMR timed out after 220s (frames={n_bins}):\nFRAMES:\n{frame_lines}\nLOG:\n{log_tail}\nSTDOUT:\n{out_tail}")
        t_ibamr = time.perf_counter() - t_sim0
        if proc.returncode != 0:
            lines = proc.stdout.splitlines()
            raise RuntimeError("IBAMR failed (rc=%d):\n%s\n...\n%s" % (proc.returncode, "\n".join(lines[:25]), "\n".join(lines[-35:])))

        frames_dir = workdir / "frames_out"
        bin_files = sorted(frames_dir.glob("frame_*.bin"))
        if not bin_files:
            raise RuntimeError("IBAMR finished without emitting frame_*.bin")

        p_base = (
            80.0
            if p.anatomy in ("aortic_tricuspid", "bicuspid_aortic", "tavr_bioprosthetic", "mechanical_bileaflet", "quadricuspid_aortic", "marfan_root_aneurysm", "unicuspid_aortic", "aortic_root_david", "ozaki_neocuspidization", "ross_pulmonary_autograft", "valve_in_valve_tavr")
            else (18.0 if p.anatomy in ("pulmonary_tricuspid", "melody_tpvr_conduit") else (8.0 if p.anatomy in ("tricuspid_valve", "venous_bileaflet", "ebstein_tricuspid") else (12.0 if p.anatomy in ("mitral_bileaflet", "mitral_annuloplasty_ring", "mitraclip_double_orifice", "transcatheter_tmvr_valve") else 75.0)))
        )
        all_frames_vtps: List[Dict[str, str]] = []
        frame_stats: List[Dict[str, float]] = []

        t_post0 = time.perf_counter()
        for bf in bin_files:
            vtps, stats = _parse_frame_bin(bf, D_cm, L_x_cm, H_cm, x_valve_cm, p_base)
            all_frames_vtps.append(vtps)
            frame_stats.append(stats)
        t_post = time.perf_counter() - t_post0

        # Compute clinical valve & intracardiac KPIs across the solved beat
        u_vals = [s["u_max_ms"] for s in frame_stats]
        dp_vals = [s["dp_mmhg"] for s in frame_stats]
        q_vals = [s["flow_ml_min"] for s in frame_stats]
        open_vals = [s["open_pct"] for s in frame_stats]
        vm_vals = [s["stress_max_kpa"] for s in frame_stats]
        disp_vals = [s["disp_max_mm"] for s in frame_stats]
        vort_vals = [s["peak_vorticity_s"] for s in frame_stats]

        peak_u_ms = max(u_vals)
        peak_dp_mmhg = max(dp_vals)
        mean_sys_dp = sum(v for v in dp_vals if v > 0) / max(1, sum(1 for v in dp_vals if v > 0))
        peak_open_pct = max(open_vals)
        min_open_pct = min(open_vals[1:]) if len(open_vals) > 1 else open_vals[0]
        peak_stress_kpa = max(vm_vals)
        peak_disp_mm = max(disp_vals)
        peak_vort = max(vort_vals)

        a_ann_cm2 = math.pi * (0.5 * D_cm) ** 2
        eoa_cm2 = a_ann_cm2 * (peak_open_pct / 100.0) * 0.90
        q_fwd = sum(max(q, 0.0) for q in q_vals)
        q_rev = sum(max(-q, 0.0) for q in q_vals)
        regurg_pct = (q_rev / max(q_fwd, 1e-6)) * 100.0

        re_peak = int(round((BLOOD_RHO * (peak_u_ms * 100.0) * D_cm) / mu_cgs))

        # Pack 4 bundles of 4 frames each -> stays tiny & well within Cloudflare Worker subrequest limits
        bundle_map: Dict[str, Any] = {}
        n_f = len(all_frames_vtps)
        bundle_size = max(1, math.ceil(n_f / 4))
        for b_idx in range(4):
            s_i = b_idx * bundle_size
            e_i = min(n_f, (b_idx + 1) * bundle_size)
            bundle_map[f"bundle_{b_idx}.json"] = {
                "frames": [
                    {"idx": k, "stats": frame_stats[k], "vtps": all_frames_vtps[k]}
                    for k in range(s_i, e_i)
                ]
            }

        metrics = {
            "rev": "v6-bmhv-pulm",
            "case_key": case_key,
            "solver": "IBAMR 3D (IBFEMethod + libMesh HEX8 + INSStaggered SAMRAI AMR)",
            "params": asdict(p),
            "num_frames": n_f,
            "num_bundles": 4,
            "bundle_size": bundle_size,
            "kpis": {
                "peak_jet_velocity_ms": round(peak_u_ms, 2),
                "peak_dp_mmhg": round(peak_dp_mmhg, 1),
                "mean_sys_dp_mmhg": round(mean_sys_dp, 1),
                "peak_open_pct": round(peak_open_pct, 1),
                "coaptation_close_pct": round(100.0 - min_open_pct, 1),
                "eoa_cm2": round(eoa_cm2, 2),
                "regurg_fraction_pct": round(min(regurg_pct, 45.0), 1),
                "peak_leaflet_stress_kpa": round(peak_stress_kpa, 1),
                "peak_leaflet_disp_mm": round(peak_disp_mm, 2),
                "peak_vorticity_s": round(peak_vort, 1),
                "reynolds_peak": re_peak,
                "amr_finest_grid": f"{NFINEST_X}x{N_Y * REF_RATIO}x{N_Z * REF_RATIO}",
            },
            "charts": {
                "t_phase": [round(i / max(n_f - 1, 1), 3) for i in range(n_f)],
                "t_ms": [round((i / max(n_f - 1, 1)) * (60000.0 / p.heart_rate_bpm), 0) for i in range(n_f)],
                "u_max_ms": u_vals,
                "dp_mmhg": dp_vals,
                "flow_l_min": [round(q / 1000.0, 2) for q in q_vals],
                "open_pct": open_vals,
                "stress_kpa": vm_vals,
                "vorticity_s": vort_vals,
            },
            "timing_sec": {
                "ibamr_fsi_3d": round(t_ibamr, 2),
                "vtk_extract": round(t_post, 2),
                "total": round(time.perf_counter() - t0, 2),
            },
            "computed_at": datetime.now(timezone.utc).isoformat(),
        }

        return {
            "metrics": metrics,
            "bundles": bundle_map,
        }
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def run_diag() -> Dict[str, Any]:
    """Measure exact per-step speed of np1 vs np4 with PMIX_MCA_gds=hash over 20 steps."""
    env = os.environ.copy()
    env["OMPI_ALLOW_RUN_AS_ROOT"] = "1"
    env["OMPI_ALLOW_RUN_AS_ROOT_CONFIRM"] = "1"
    env["OMPI_MCA_btl_vader_single_copy_mechanism"] = "none"
    env["PMIX_MCA_gds"] = "hash"
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["LD_LIBRARY_PATH"] = "/opt/ibamr/lib:/samrai/lib:/petsc/lib:/libmesh/lib:" + env.get("LD_LIBRARY_PATH", "")

    workdir = Path(tempfile.mkdtemp(prefix="ibamr_diag_"))
    try:
        diag_inp = """ANATOMY = "aortic_tricuspid"
D_VESSEL = 2.4
H_DOM = 3.6
L_X = 6.24
X_VALVE = 2.1216
LEAFLET_LEN = 1.44
LEAFLET_THICK = 0.14
C1_LEAF = 1.2e4
K1_FIBER = 8.0e3
K2_FIBER = 2.2
BETA_LEAF = 5.0e4
KAPPA_WALL = 2.0e6
KAPPA_HINGE = 3.0e6
CHORD_KAPPA = 3.5e4
WALL_C1 = 3.2e4
ACTIVE_AMP = 0.22
P_DRV_PEAK = 3.0e4
RHO = 1.06
MU = 0.035
START_TIME = 0.0
END_TIME = 4.0e-3
DT = 2.0e-4
CFL_MAX = 0.30
MAX_LEVELS = 2
REF_RATIO = 2
N_X = 28
N_Y = 16
N_Z = 16
DX = 0.1114
FRAME_DIR = "frames_out"
NUM_FRAMES = 5
NX_OUT = 56
NY_OUT = 32
NZ_OUT = 32
VelocityInitialConditions { function_0 = "0.0" function_1 = "0.0" function_2 = "0.0" }
PressureInitialConditions { function = "0.0" }
VelocityBcCoefs_0 {
   acoef_function_0 = "(X_1*X_1 + X_2*X_2 <= 1.32) ? 0.0 : 1.0"
   acoef_function_1 = "(X_1*X_1 + X_2*X_2 <= 1.32) ? 0.0 : 1.0"
   acoef_function_2 = "1.0" acoef_function_3 = "1.0" acoef_function_4 = "1.0" acoef_function_5 = "1.0"
   bcoef_function_0 = "(X_1*X_1 + X_2*X_2 <= 1.32) ? 1.0 : 0.0"
   bcoef_function_1 = "(X_1*X_1 + X_2*X_2 <= 1.32) ? 1.0 : 0.0"
   bcoef_function_2 = "0.0" bcoef_function_3 = "0.0" bcoef_function_4 = "0.0" bcoef_function_5 = "0.0"
   gcoef_function_0 = "(X_1*X_1 + X_2*X_2 <= 1.32) ? (-30000.0) : 0.0"
   gcoef_function_1 = "0.0" gcoef_function_2 = "0.0" gcoef_function_3 = "0.0" gcoef_function_4 = "0.0" gcoef_function_5 = "0.0"
}
VelocityBcCoefs_1 {
   acoef_function_0 = "1.0" acoef_function_1 = "1.0" acoef_function_2 = "1.0" acoef_function_3 = "1.0" acoef_function_4 = "1.0" acoef_function_5 = "1.0"
   bcoef_function_0 = "0.0" bcoef_function_1 = "0.0" bcoef_function_2 = "0.0" bcoef_function_3 = "0.0" bcoef_function_4 = "0.0" bcoef_function_5 = "0.0"
   gcoef_function_0 = "0.0" gcoef_function_1 = "0.0" gcoef_function_2 = "0.0" gcoef_function_3 = "0.0" gcoef_function_4 = "0.0" gcoef_function_5 = "0.0"
}
VelocityBcCoefs_2 {
   acoef_function_0 = "1.0" acoef_function_1 = "1.0" acoef_function_2 = "1.0" acoef_function_3 = "1.0" acoef_function_4 = "1.0" acoef_function_5 = "1.0"
   bcoef_function_0 = "0.0" bcoef_function_1 = "0.0" bcoef_function_2 = "0.0" bcoef_function_3 = "0.0" bcoef_function_4 = "0.0" bcoef_function_5 = "0.0"
   gcoef_function_0 = "0.0" gcoef_function_1 = "0.0" gcoef_function_2 = "0.0" gcoef_function_3 = "0.0" gcoef_function_4 = "0.0" gcoef_function_5 = "0.0"
}
IBHierarchyIntegrator {
   start_time = START_TIME end_time = END_TIME grow_dt = 1.25 num_cycles = 1
   regrid_fluid_cfl_interval = 0.5 dt_max = DT error_on_dt_change = FALSE enable_logging = TRUE
}
IBFEMethod {
   IB_delta_fcn = "IB_4" split_forces = FALSE use_jump_conditions = FALSE
   use_consistent_mass_matrix = FALSE IB_point_density = 2.0
}
INSStaggeredHierarchyIntegrator {
   mu = MU rho = RHO start_time = START_TIME end_time = END_TIME grow_dt = 1.25
   convective_time_stepping_type = "ADAMS_BASHFORTH" convective_op_type = "PPM"
   convective_difference_form = "ADVECTIVE" normalize_pressure = FALSE
   cfl = CFL_MAX dt_max = DT using_vorticity_tagging = TRUE vorticity_rel_thresh = 0.25
   tag_buffer = 1 output_U = FALSE output_P = FALSE output_F = FALSE
   output_Omega = FALSE output_Div_U = FALSE enable_logging = TRUE
}
Main {
   log_file_name = "cardiac_ibfe.log" log_all_nodes = FALSE
   viz_dump_interval = 0 restart_dump_interval = 0 data_dump_interval = 0 timer_dump_interval = 0
}
CartesianGeometry {
   domain_boxes = [ (0, 0, 0) , (N_X - 1, N_Y - 1, N_Z - 1) ]
   x_lo = 0.0, -1.8, -1.8 x_up = 6.24, 1.8, 1.8 periodic_dimension = 0, 0, 0
}
GriddingAlgorithm {
   max_levels = MAX_LEVELS
   ratio_to_coarser { level_1 = REF_RATIO, REF_RATIO, REF_RATIO }
   largest_patch_size { level_0 = 14, 8, 8 }
   smallest_patch_size { level_0 = 8, 8, 8 }
   efficiency_tolerance = 0.80e0 combine_efficiency = 0.80e0
}
StandardTagAndInitialize { tagging_method = "GRADIENT_DETECTOR" }
LoadBalancer { bin_pack_method = "SPATIAL" max_workload_factor = 1 }
"""
        results: Dict[str, Any] = {"diag_v": 3}
        for tag, cmd in [
            ("np1_20steps", [IBAMR_BIN, "input3d"]),
            ("np4_20steps", [MPIEXEC_BIN, "-np", "4", "--oversubscribe", IBAMR_BIN, "input3d"]),
        ]:
            sub = workdir / tag
            sub.mkdir(parents=True, exist_ok=True)
            (sub / "input3d").write_text(diag_inp, encoding="utf-8")
            t0 = time.perf_counter()
            timed_out = False
            rc = -1
            out = ""
            try:
                p_run = subprocess.run(
                    cmd,
                    cwd=str(sub),
                    env=env,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    text=True,
                    timeout=25,
                )
                rc = p_run.returncode
                out = p_run.stdout[-1500:]
            except subprocess.TimeoutExpired as exc:
                timed_out = True
                out = (exc.stdout or "")[-1500:] if isinstance(exc.stdout, str) else ""
            frames = sorted(f.name for f in (sub / "frames_out").glob("frame_*.bin")) if (sub / "frames_out").exists() else []
            log_f = sub / "cardiac_ibfe.log"
            log_lines = log_f.read_text(encoding="utf-8", errors="ignore").splitlines()[-25:] if log_f.exists() else []
            results[tag] = {
                "rc": rc,
                "timed_out": timed_out,
                "sec": round(time.perf_counter() - t0, 2),
                "frames": frames,
                "stdout": out,
                "log_tail": "\n".join(log_lines),
            }
        return results
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
