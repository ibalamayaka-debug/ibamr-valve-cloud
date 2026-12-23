"""
Modal Serverless Engine for IBAMR 3D Cardiac Valve & Chamber FSI
Builds genuine IBAMR (`IBAMR/IBAMR`) + libMesh FEM + SAMRAI AMR in a cached base layer,
then compiles `/opt/ibamr/bin/cardiac_ibfe_3d` in its own fast layer.
"""

import os
from pathlib import Path

import modal

app = modal.App("ibamr-valve-3d")

HERE = Path(__file__).parent

image = (
    modal.Image.from_registry("wellsd2/ibamr:ibamr-0.20-dependencies-ubuntu", add_python="3.11")
    .add_local_file(str(HERE / "build_ibamr.sh"), "/tmp/build_ibamr.sh", copy=True)
    .run_commands("bash /tmp/build_ibamr.sh && rm -f /tmp/build_ibamr.sh")
    .run_commands("mkdir -p /opt/cardiac_src /tmp/cardiac_build")
    .add_local_file(str(HERE / "CMakeLists.txt"), "/opt/cardiac_src/CMakeLists.txt", copy=True)
    .add_local_file(str(HERE / "cardiac_ibfe_3d.cpp"), "/opt/cardiac_src/cardiac_ibfe_3d.cpp", copy=True)
    .run_commands(
        "cmake -GNinja -DCMAKE_PREFIX_PATH=/opt/ibamr -DCMAKE_INSTALL_PREFIX=/opt/ibamr -S /opt/cardiac_src -B /tmp/cardiac_build && "
        "ninja -C /tmp/cardiac_build install && "
        "rm -rf /opt/cardiac_src /tmp/cardiac_build"
    )
    .pip_install("numpy", "vtk", "fastapi", "uvicorn")
    .add_local_file(str(HERE / "ibamr_solver.py"), "/app/ibamr_solver.py", copy=True)
)


@app.function(
    image=image,
    cpu=12.0,
    memory=16384,
    timeout=360,
    scaledown_window=60,
    secrets=[modal.Secret.from_name("pipe-calc3d-secrets")],
)
@modal.asgi_app()
def fastapi_app():
    import sys

    sys.path.insert(0, "/app")
    from fastapi import Body, FastAPI, Header, HTTPException
    from ibamr_solver import ValveSimParams, run_valve_fsi_3d

    web_app = FastAPI(title="3D Cardiac Valve & Chamber FSI — IBAMR (IBFEMethod)")

    @web_app.get("/health")
    def health():
        return {
            "status": "ok",
            "rev": "v13-melody-viv",
            "engine": "IBAMR-3D-IBFEMethod-libMesh-SAMRAI-AMR",
            "anatomies": ["aortic_tricuspid", "bicuspid_aortic", "tavr_bioprosthetic", "mechanical_bileaflet", "pulmonary_tricuspid", "tricuspid_valve", "venous_bileaflet", "quadricuspid_aortic", "marfan_root_aneurysm", "unicuspid_aortic", "mitral_annuloplasty_ring", "aortic_root_david", "ebstein_tricuspid", "mitraclip_double_orifice", "ozaki_neocuspidization", "ross_pulmonary_autograft", "transcatheter_tmvr_valve", "valve_in_valve_tavr", "melody_tpvr_conduit", "mitral_bileaflet", "lv_chamber"],
        }

    @web_app.post("/simulate")
    def simulate(payload: dict = Body(...), authorization: str | None = Header(default=None)):
        expected = os.environ.get("COMPUTE_AUTH_TOKEN", "")
        if expected and (not authorization or authorization != f"Bearer {expected}"):
            raise HTTPException(status_code=401, detail="Unauthorized")
        try:
            params = ValveSimParams(
                anatomy=str(payload.get("anatomy", "aortic_tricuspid")),
                annulus_diameter_mm=float(payload.get("annulus_diameter_mm", 24.0)),
                leaflet_modulus_kpa=float(payload.get("leaflet_modulus_kpa", 55.0)),
                driving_dp_mmhg=float(payload.get("driving_dp_mmhg", 65.0)),
                heart_rate_bpm=float(payload.get("heart_rate_bpm", 72.0)),
                blood_viscosity_mpas=float(payload.get("blood_viscosity_mpas", 3.5)),
            )
            return run_valve_fsi_3d(params)
        except Exception as exc:
            raise HTTPException(status_code=500, detail=str(exc))

    return web_app
