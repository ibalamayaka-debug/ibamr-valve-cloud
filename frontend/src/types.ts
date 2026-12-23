export type AnatomyMode =
  | 'aortic_tricuspid'
  | 'bicuspid_aortic'
  | 'tavr_bioprosthetic'
  | 'mechanical_bileaflet'
  | 'pulmonary_tricuspid'
  | 'tricuspid_valve'
  | 'venous_bileaflet'
  | 'quadricuspid_aortic'
  | 'marfan_root_aneurysm'
  | 'unicuspid_aortic'
  | 'mitral_annuloplasty_ring'
  | 'aortic_root_david'
  | 'ebstein_tricuspid'
  | 'mitraclip_double_orifice'
  | 'ozaki_neocuspidization'
  | 'ross_pulmonary_autograft'
  | 'transcatheter_tmvr_valve'
  | 'valve_in_valve_tavr'
  | 'melody_tpvr_conduit'
  | 'mitral_bileaflet'
  | 'lv_chamber';
export type FluidFieldId = 'U_mag' | 'Vorticity_s' | 'p_mmhg';
export type LeafletFieldId = 'Stress_kpa' | 'Disp_mm' | 'Leaflet_ID';
export type PaletteId = 'cardiac' | 'coolwarm' | 'viridis';

export interface ValveSimParams {
  anatomy: AnatomyMode;
  annulus_diameter_mm: number;
  leaflet_modulus_kpa: number;
  driving_dp_mmhg: number;
  heart_rate_bpm: number;
  blood_viscosity_mpas: number;
}

export interface ValveKPIs {
  peak_jet_velocity_ms: number;
  peak_dp_mmhg: number;
  mean_sys_dp_mmhg: number;
  peak_open_pct: number;
  coaptation_close_pct: number;
  eoa_cm2: number;
  regurg_fraction_pct: number;
  peak_leaflet_stress_kpa: number;
  peak_leaflet_disp_mm: number;
  peak_vorticity_s: number;
  reynolds_peak: number;
  amr_finest_grid: string;
}

export interface ValveCharts {
  t_phase: number[];
  t_ms: number[];
  u_max_ms: number[];
  dp_mmhg: number[];
  flow_l_min: number[];
  open_pct: number[];
  stress_kpa: number[];
  vorticity_s: number[];
}

export interface ValveSimMetrics {
  case_key: string;
  solver: string;
  params: ValveSimParams;
  num_frames: number;
  num_bundles: number;
  bundle_size: number;
  kpis: ValveKPIs;
  charts: ValveCharts;
  timing_sec: {
    ibamr_fsi_3d: number;
    vtk_extract: number;
    total: number;
  };
  computed_at: string;
}

export interface ValveFrameStats {
  frame_idx: number;
  t_s: number;
  u_max_ms: number;
  dp_mmhg: number;
  flow_ml_min: number;
  open_pct: number;
  stress_max_kpa: number;
  disp_max_mm: number;
  peak_vorticity_s: number;
}

export interface ValveFrameData {
  idx: number;
  stats: ValveFrameStats;
  vtps: {
    leaflets: string;
    chamber: string;
    slice_long: string;
    slice_cross: string;
    streamlines: string;
    vortex: string;
  };
}

export interface ValveSimResponse {
  status: string;
  cached: boolean;
  backend: string;
  case_key: string;
  metrics: ValveSimMetrics;
  urls: {
    metrics: string;
    bundles: string[];
  };
}
