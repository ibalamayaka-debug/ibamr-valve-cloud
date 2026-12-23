import React, { useEffect, useMemo, useState } from 'react';
import {
  Activity,
  AlertCircle,
  Database,
  Eye,
  HeartPulse,
  Loader2,
  PanelLeftClose,
  PanelLeftOpen,
  Play,
  Timer,
  Zap,
} from 'lucide-react';
import { Valve3DViewer } from './components/Valve3DViewer';
import { ValveCharts } from './components/ValveCharts';
import { detectInitialLang, TRANSLATIONS, type Lang } from './i18n';
import type {
  AnatomyMode,
  FluidFieldId,
  LeafletFieldId,
  PaletteId,
  ValveFrameData,
  ValveSimMetrics,
  ValveSimParams,
  ValveSimResponse,
} from './types';

const DEFAULT_PARAMS: ValveSimParams = {
  anatomy: 'aortic_tricuspid',
  annulus_diameter_mm: 24.0,
  leaflet_modulus_kpa: 55,
  driving_dp_mmhg: 65,
  heart_rate_bpm: 72,
  blood_viscosity_mpas: 3.5,
};

function makeCachedResp(m: ValveSimMetrics): ValveSimResponse {
  return {
    status: 'ok',
    cached: true,
    backend: 'cloudflare-kv-cache',
    case_key: m.case_key,
    metrics: m,
    urls: {
      metrics: `/api/results/${m.case_key}/metrics.json`,
      bundles: [
        `/api/results/${m.case_key}/bundle_0.json`,
        `/api/results/${m.case_key}/bundle_1.json`,
        `/api/results/${m.case_key}/bundle_2.json`,
        `/api/results/${m.case_key}/bundle_3.json`,
      ],
    },
  };
}

function estimateScale(p: ValveSimParams) {
  const rho = 1060;
  const mu = p.blood_viscosity_mpas * 1e-3;
  const dpNetPa = 0.34 * p.driving_dp_mmhg * 133.322;
  const uEst = Math.sqrt((2 * dpNetPa) / rho) * 0.85;
  const re = (rho * uEst * (p.annulus_diameter_mm * 1e-3)) / mu;
  return { uEst, re };
}

export const App: React.FC = () => {
  const [lang, setLang] = useState<Lang>(detectInitialLang);
  const [sidebarOpen, setSidebarOpen] = useState(true);
  const [params, setParams] = useState<ValveSimParams>(DEFAULT_PARAMS);

  const [fluidField, setFluidField] = useState<FluidFieldId>('U_mag');
  const [leafletField, setLeafletField] = useState<LeafletFieldId>('Stress_kpa');
  const [palette, setPalette] = useState<PaletteId>('cardiac');
  const [showChamber, setShowChamber] = useState(true);
  const [wallOpacity, setWallOpacity] = useState(0.32);
  const [cutaway, setCutaway] = useState(true);
  const [showLong, setShowLong] = useState(true);
  const [showCross, setShowCross] = useState(false);
  const [showVortex, setShowVortex] = useState(true);
  const [showStreams, setShowStreams] = useState(true);
  const [showEdges, setShowEdges] = useState(false);

  const [result, setResult] = useState<ValveSimResponse | null>(null);
  const [frames, setFrames] = useState<ValveFrameData[]>([]);
  const [framesLoading, setFramesLoading] = useState(false);
  const [activeFrame, setActiveFrame] = useState(4);
  const [playing, setPlaying] = useState(true);
  const [speed, setSpeed] = useState(1);

  const [cachedList, setCachedList] = useState<ValveSimMetrics[]>([]);
  const [solving, setSolving] = useState(false);
  const [error, setError] = useState('');

  const t = TRANSLATIONS[lang];
  const est = useMemo(() => estimateScale(params), [params]);

  useEffect(() => {
    document.title = t.pageTitle;
    document.documentElement.lang = lang === 'zh' ? 'zh-CN' : 'en';
    try { localStorage.setItem('ibamr_valve_lang', lang); } catch {}
  }, [lang, t.pageTitle]);

  // Load 4 frame bundles whenever result.case_key changes
  useEffect(() => {
    if (!result?.urls?.bundles?.length) return;
    let cancelled = false;
    setFramesLoading(true);
    (async () => {
      try {
        const resps = await Promise.all(
          result.urls.bundles.map(async (u) => {
            const r = await fetch(u);
            if (!r.ok) throw new Error(`Failed loading ${u}`);
            return (await r.json()) as { frames: ValveFrameData[] };
          })
        );
        if (cancelled) return;
        const merged = resps.flatMap((x) => x.frames).sort((a, b) => a.idx - b.idx);
        setFrames(merged);
        setActiveFrame(Math.min(4, Math.max(0, merged.length - 1)));
      } catch (e) {
        if (!cancelled) setError((e as Error).message);
      } finally {
        if (!cancelled) setFramesLoading(false);
      }
    })();
    return () => {
      cancelled = true;
    };
  }, [result?.case_key]);

  // Fetch cached cases on boot
  useEffect(() => {
    (async () => {
      try {
        const res = await fetch('/api/cases');
        if (!res.ok) return;
        const d = (await res.json()) as { cases?: ValveSimMetrics[] };
        const list = d.cases ?? [];
        setCachedList(list);
        if (list.length > 0) {
          setParams(list[0].params);
          setResult(makeCachedResp(list[0]));
        }
      } catch {}
    })();
  }, []);

  // Cardiac Beat Loop playback timer
  useEffect(() => {
    if (!playing || frames.length <= 1) return;
    const ms = Math.max(70, Math.round(180 / speed));
    const id = window.setInterval(() => {
      setActiveFrame((prev) => (prev + 1) % frames.length);
    }, ms);
    return () => window.clearInterval(id);
  }, [playing, frames.length, speed]);

  const handleSimulate = async () => {
    setSolving(true);
    setError('');
    try {
      const res = await fetch('/api/simulate', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify(params),
      });
      const data = (await res.json()) as ValveSimResponse & { error?: string };
      if (!res.ok) throw new Error(data.error || `Error ${res.status}`);
      setResult(data);
      setParams(data.metrics.params);
      const cr = await fetch('/api/cases');
      if (cr.ok) {
        const cd = (await cr.json()) as { cases?: ValveSimMetrics[] };
        setCachedList(cd.cases ?? []);
      }
    } catch (e) {
      setError((e as Error).message);
    } finally {
      setSolving(false);
    }
  };

  const k = result?.metrics.kpis;
  const tm = result?.metrics.timing_sec;

  const PRESETS: Array<{ label: string; p: ValveSimParams }> = [
    {
      label: '🎯 瓣中瓣 ViV-TAVR 衰败生物瓣挽救 (双支架缩腰高梯度 · D=21 mm)',
      p: { anatomy: 'valve_in_valve_tavr', annulus_diameter_mm: 21.0, leaflet_modulus_kpa: 92, driving_dp_mmhg: 86, heart_rate_bpm: 74, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🎵 经导管肺动脉瓣置换 Melody TPVR (牛颈静脉瓣低压管道 · D=22 mm)',
      p: { anatomy: 'melody_tpvr_conduit', annulus_diameter_mm: 22.0, leaflet_modulus_kpa: 36, driving_dp_mmhg: 24, heart_rate_bpm: 76, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🌱 Ross 自体肺动脉瓣根部移植 (柔顺活体三叶 + 扩张新窦 · D=26 mm)',
      p: { anatomy: 'ross_pulmonary_autograft', annulus_diameter_mm: 26.0, leaflet_modulus_kpa: 38, driving_dp_mmhg: 66, heart_rate_bpm: 72, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '⚙️ 经导管二尖瓣置换 TMVR 生物瓣 (圆柱支架凸入 LVOT · D=29 mm)',
      p: { anatomy: 'transcatheter_tmvr_valve', annulus_diameter_mm: 29.0, leaflet_modulus_kpa: 76, driving_dp_mmhg: 34, heart_rate_bpm: 74, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '📎 经导管 MitraClip 缘对缘双瓣口修复 (8字缩腰 + 双孔射流 · D=28 mm)',
      p: { anatomy: 'mitraclip_double_orifice', annulus_diameter_mm: 28.0, leaflet_modulus_kpa: 52, driving_dp_mmhg: 32, heart_rate_bpm: 74, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🌸 Ozaki 自体心包主动脉瓣重建 AVNeo (高对合柔顺三叶 · D=25 mm)',
      p: { anatomy: 'ozaki_neocuspidization', annulus_diameter_mm: 25.0, leaflet_modulus_kpa: 44, driving_dp_mmhg: 66, heart_rate_bpm: 70, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🛡️ David V 保留主动脉瓣人工血管再植 (Valsalva 新窦 + 深度对合)',
      p: { anatomy: 'aortic_root_david', annulus_diameter_mm: 24.0, leaflet_modulus_kpa: 52, driving_dp_mmhg: 68, heart_rate_bpm: 70, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '⛵ 先天性 Ebstein 三尖瓣下移畸形 (帆状巨大前叶 + 房化右室)',
      p: { anatomy: 'ebstein_tricuspid', annulus_diameter_mm: 32.0, leaflet_modulus_kpa: 36, driving_dp_mmhg: 24, heart_rate_bpm: 82, blood_viscosity_mpas: 3.6 },
    },
    {
      label: '🔑 先天性单叶主动脉瓣 UAV (融合穹窿 + 偏心钥匙孔射流 · 180 kPa)',
      p: { anatomy: 'unicuspid_aortic', annulus_diameter_mm: 21.0, leaflet_modulus_kpa: 180, driving_dp_mmhg: 95, heart_rate_bpm: 78, blood_viscosity_mpas: 3.6 },
    },
    {
      label: '💍 二尖瓣鞍形刚性成形环修复 (椭圆缩环 + 深度对合 · D=26 mm)',
      p: { anatomy: 'mitral_annuloplasty_ring', annulus_diameter_mm: 26.0, leaflet_modulus_kpa: 48, driving_dp_mmhg: 35, heart_rate_bpm: 72, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🍀 先天性四叶主动脉瓣 QAV (3 大叶 + 1 副叶 · D=24 mm)',
      p: { anatomy: 'quadricuspid_aortic', annulus_diameter_mm: 24.0, leaflet_modulus_kpa: 65, driving_dp_mmhg: 70, heart_rate_bpm: 74, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🎈 马方综合征主动脉根部大瘤扩张 (D=30 mm · 牵拉对合不全)',
      p: { anatomy: 'marfan_root_aneurysm', annulus_diameter_mm: 30.0, leaflet_modulus_kpa: 48, driving_dp_mmhg: 75, heart_rate_bpm: 72, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '💙 右心三尖瓣扩张反流 (D=32 mm · 32 kPa 柔软非对称三叶)',
      p: { anatomy: 'tricuspid_valve', annulus_diameter_mm: 32.0, leaflet_modulus_kpa: 32, driving_dp_mmhg: 25, heart_rate_bpm: 76, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🩸 深静脉双叶瓣膜 & DVT 窦袋滞留涡 (D=18 mm · 22 mmHg)',
      p: { anatomy: 'venous_bileaflet', annulus_diameter_mm: 18.0, leaflet_modulus_kpa: 40, driving_dp_mmhg: 22, heart_rate_bpm: 58, blood_viscosity_mpas: 4.4 },
    },
    {
      label: '⚙️ 圣犹达双叶机械瓣 BMHV (240 kPa 刚性双片 · 三股射流)',
      p: { anatomy: 'mechanical_bileaflet', annulus_diameter_mm: 24.0, leaflet_modulus_kpa: 240, driving_dp_mmhg: 75, heart_rate_bpm: 75, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🫁 肺动脉瓣 & 扩张肺动脉干 (D=27 mm · 28 mmHg 低压)',
      p: { anatomy: 'pulmonary_tricuspid', annulus_diameter_mm: 27.0, leaflet_modulus_kpa: 35, driving_dp_mmhg: 28, heart_rate_bpm: 70, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🪨 重度钙化二叶主动脉瓣狭窄 (BAV 320 kPa · 115 mmHg)',
      p: { anatomy: 'bicuspid_aortic', annulus_diameter_mm: 23.0, leaflet_modulus_kpa: 320, driving_dp_mmhg: 115, heart_rate_bpm: 85, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🩺 TAVR 瓣叶增厚/血栓退化 (HALT 260 kPa · D=21 mm)',
      p: { anatomy: 'tavr_bioprosthetic', annulus_diameter_mm: 21.0, leaflet_modulus_kpa: 260, driving_dp_mmhg: 95, heart_rate_bpm: 82, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🌀 先天性二叶主动脉瓣 BAV (偏心射流 + 升主动脉扩张)',
      p: { anatomy: 'bicuspid_aortic', annulus_diameter_mm: 25.0, leaflet_modulus_kpa: 145, driving_dp_mmhg: 88, heart_rate_bpm: 78, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🦾 TAVR 经导管生物瓣膜 (瓣上三叶 + 新窦滞留涡)',
      p: { anatomy: 'tavr_bioprosthetic', annulus_diameter_mm: 23.0, leaflet_modulus_kpa: 115, driving_dp_mmhg: 70, heart_rate_bpm: 72, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '💓 二尖瓣扩张脱垂高负荷 (D=32 mm · 30 kPa 软瓣)',
      p: { anatomy: 'mitral_bileaflet', annulus_diameter_mm: 32.0, leaflet_modulus_kpa: 30, driving_dp_mmhg: 80, heart_rate_bpm: 92, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🔥 高血压高阻心室 + 硬化流出道瓣 (110 mmHg · 195 kPa)',
      p: { anatomy: 'lv_chamber', annulus_diameter_mm: 22.0, leaflet_modulus_kpa: 195, driving_dp_mmhg: 110, heart_rate_bpm: 95, blood_viscosity_mpas: 4.8 },
    },
    {
      label: '🫀 正常主动脉三叶瓣 (55 kPa 柔软开合)',
      p: { anatomy: 'aortic_tricuspid', annulus_diameter_mm: 24.0, leaflet_modulus_kpa: 55, driving_dp_mmhg: 65, heart_rate_bpm: 72, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🪨 钙化重度主动脉瓣狭窄 (260 kPa 僵硬瓣膜)',
      p: { anatomy: 'aortic_tricuspid', annulus_diameter_mm: 24.0, leaflet_modulus_kpa: 260, driving_dp_mmhg: 95, heart_rate_bpm: 80, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '💔 二尖瓣双叶 + 腱索 E/A 灌注 (D=28 mm)',
      p: { anatomy: 'mitral_bileaflet', annulus_diameter_mm: 28.0, leaflet_modulus_kpa: 45, driving_dp_mmhg: 45, heart_rate_bpm: 70, blood_viscosity_mpas: 3.5 },
    },
    {
      label: '🩸 左心室心肌收缩泵血 + 流出道瓣 FSI',
      p: { anatomy: 'lv_chamber', annulus_diameter_mm: 24.0, leaflet_modulus_kpa: 50, driving_dp_mmhg: 75, heart_rate_bpm: 75, blood_viscosity_mpas: 3.5 },
    },
  ];

  return (
    <div className={`app-layout ${sidebarOpen ? '' : 'sidebar-collapsed'}`}>
      <aside className="sidebar">
        <div className="brand">
          <div className="brand-top">
            <div className="brand-badge">{t.badge}</div>
            <div className="lang-switch">
              <button type="button" className={lang === 'zh' ? 'active' : ''} onClick={() => setLang('zh')}>中文</button>
              <button type="button" className={lang === 'en' ? 'active' : ''} onClick={() => setLang('en')}>EN</button>
            </div>
          </div>
          <h1>{t.title}</h1>
          <p>{t.subtitle}</p>
        </div>

        <section className="panel-section">
          <div className="section-title"><HeartPulse size={14} /> {t.sectionInput}</div>

          <div>
            <span className="sub-label">{t.presetsTitle}</span>
            <div className="preset-grid">
              {PRESETS.map((item) => (
                <button key={item.label} type="button" className="chip-preset" onClick={() => setParams(item.p)}>
                  {item.label}
                </button>
              ))}
            </div>
          </div>

          <label className="select-row">
            <span>{t.anatomyLabel}</span>
            <select
              value={params.anatomy}
              onChange={(e) => setParams({ ...params, anatomy: e.target.value as AnatomyMode })}
            >
              <option value="aortic_tricuspid">{t.anatAortic}</option>
              <option value="bicuspid_aortic">{t.anatBav}</option>
              <option value="tavr_bioprosthetic">{t.anatTavr}</option>
              <option value="mechanical_bileaflet">{t.anatBmhv}</option>
              <option value="pulmonary_tricuspid">{t.anatPulm}</option>
              <option value="tricuspid_valve">{t.anatTricuspid}</option>
              <option value="venous_bileaflet">{t.anatVenous}</option>
              <option value="quadricuspid_aortic">{t.anatQav}</option>
              <option value="marfan_root_aneurysm">{t.anatMarfan}</option>
              <option value="unicuspid_aortic">{t.anatUav}</option>
              <option value="mitral_annuloplasty_ring">{t.anatAnnuloplasty}</option>
              <option value="aortic_root_david">{t.anatDavid}</option>
              <option value="ebstein_tricuspid">{t.anatEbstein}</option>
              <option value="mitraclip_double_orifice">{t.anatMitraClip}</option>
              <option value="ozaki_neocuspidization">{t.anatOzaki}</option>
              <option value="ross_pulmonary_autograft">{t.anatRoss}</option>
              <option value="transcatheter_tmvr_valve">{t.anatTmvr}</option>
              <option value="valve_in_valve_tavr">{t.anatVivTavr}</option>
              <option value="melody_tpvr_conduit">{t.anatMelodyTpvr}</option>
              <option value="mitral_bileaflet">{t.anatMitral}</option>
              <option value="lv_chamber">{t.anatLV}</option>
            </select>
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.diameter}</span>
              <input type="number" min={18} max={34} step={0.5} value={params.annulus_diameter_mm} onChange={(e) => setParams({ ...params, annulus_diameter_mm: Number(e.target.value) })} />
            </div>
            <input type="range" min={18} max={34} step={0.5} value={params.annulus_diameter_mm} onChange={(e) => setParams({ ...params, annulus_diameter_mm: Number(e.target.value) })} />
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.modulus}</span>
              <input type="number" min={25} max={450} step={5} value={params.leaflet_modulus_kpa} onChange={(e) => setParams({ ...params, leaflet_modulus_kpa: Number(e.target.value) })} />
            </div>
            <input type="range" min={25} max={450} step={5} value={params.leaflet_modulus_kpa} onChange={(e) => setParams({ ...params, leaflet_modulus_kpa: Number(e.target.value) })} />
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.dpDrive}</span>
              <input type="number" min={20} max={120} step={5} value={params.driving_dp_mmhg} onChange={(e) => setParams({ ...params, driving_dp_mmhg: Number(e.target.value) })} />
            </div>
            <input type="range" min={20} max={120} step={5} value={params.driving_dp_mmhg} onChange={(e) => setParams({ ...params, driving_dp_mmhg: Number(e.target.value) })} />
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.heartRate}</span>
              <input type="number" min={50} max={120} step={2} value={params.heart_rate_bpm} onChange={(e) => setParams({ ...params, heart_rate_bpm: Number(e.target.value) })} />
            </div>
            <input type="range" min={50} max={120} step={2} value={params.heart_rate_bpm} onChange={(e) => setParams({ ...params, heart_rate_bpm: Number(e.target.value) })} />
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.viscosity}</span>
              <input type="number" min={2.5} max={6.0} step={0.1} value={params.blood_viscosity_mpas} onChange={(e) => setParams({ ...params, blood_viscosity_mpas: Number(e.target.value) })} />
            </div>
            <input type="range" min={2.5} max={6.0} step={0.1} value={params.blood_viscosity_mpas} onChange={(e) => setParams({ ...params, blood_viscosity_mpas: Number(e.target.value) })} />
          </label>

          <div className="live-est-card">
            <span>{t.estBernoulli}: <strong>{est.uEst.toFixed(2)} m/s</strong></span>
            <span>{t.estRe}: <strong>{Math.round(est.re)}</strong></span>
          </div>

          <button type="button" className="run-btn" disabled={solving} onClick={handleSimulate}>
            {solving ? <Loader2 size={15} className="spin" /> : <Play size={15} />}
            {solving ? t.runningBtn : t.runBtn}
          </button>

          {error && (
            <div className="error-banner">
              <AlertCircle size={14} style={{ flexShrink: 0, marginTop: 1 }} />
              <span>{error}</span>
            </div>
          )}
        </section>

        <section className="panel-section">
          <div className="section-title"><Eye size={14} /> {t.sectionDisplay}</div>

          <label className="select-row">
            <span>{t.fluidFieldLabel}</span>
            <select value={fluidField} onChange={(e) => setFluidField(e.target.value as FluidFieldId)}>
              <option value="U_mag">{t.fieldU}</option>
              <option value="Vorticity_s">{t.fieldVort}</option>
              <option value="p_mmhg">{t.fieldP}</option>
            </select>
          </label>

          <label className="select-row">
            <span>{t.leafFieldLabel}</span>
            <select value={leafletField} onChange={(e) => setLeafletField(e.target.value as LeafletFieldId)}>
              <option value="Stress_kpa">{t.leafStress}</option>
              <option value="Disp_mm">{t.leafDisp}</option>
              <option value="Leaflet_ID">{t.leafId}</option>
            </select>
          </label>

          <label className="select-row">
            <span>{t.paletteLabel}</span>
            <select value={palette} onChange={(e) => setPalette(e.target.value as PaletteId)}>
              <option value="cardiac">Cardiac Heat / Jet</option>
              <option value="coolwarm">CoolWarm Divergence</option>
              <option value="viridis">Viridis Scientific</option>
            </select>
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.wallOpacity}</span>
              <span>{Math.round(wallOpacity * 100)}%</span>
            </div>
            <input type="range" min={0.1} max={0.9} step={0.05} value={wallOpacity} onChange={(e) => setWallOpacity(Number(e.target.value))} />
          </label>

          <label className="check-row"><input type="checkbox" checked={showChamber} onChange={(e) => setShowChamber(e.target.checked)} /> {t.toggleChamber}</label>
          <label className="check-row"><input type="checkbox" checked={cutaway} onChange={(e) => setCutaway(e.target.checked)} /> {t.toggleCutaway}</label>
          <label className="check-row"><input type="checkbox" checked={showLong} onChange={(e) => setShowLong(e.target.checked)} /> {t.toggleLong}</label>
          <label className="check-row"><input type="checkbox" checked={showCross} onChange={(e) => setShowCross(e.target.checked)} /> {t.toggleCross}</label>
          <label className="check-row"><input type="checkbox" checked={showVortex} onChange={(e) => setShowVortex(e.target.checked)} /> {t.toggleVortex}</label>
          <label className="check-row"><input type="checkbox" checked={showStreams} onChange={(e) => setShowStreams(e.target.checked)} /> {t.toggleStreams}</label>
          <label className="check-row"><input type="checkbox" checked={showEdges} onChange={(e) => setShowEdges(e.target.checked)} /> {t.toggleMesh}</label>
        </section>

        {cachedList.length > 0 && (
          <section className="panel-section">
            <div className="section-title"><Database size={14} /> {t.recentCases}</div>
            <div className="cache-list">
              {cachedList.map((c) => (
                <button
                  key={c.case_key}
                  type="button"
                  className={`cache-item ${result?.case_key === c.case_key ? 'active' : ''}`}
                  onClick={() => {
                    setParams(c.params);
                    setResult(makeCachedResp(c));
                  }}
                >
                  <span>{c.params.anatomy} · D{c.params.annulus_diameter_mm} · E{c.params.leaflet_modulus_kpa}kPa</span>
                  <strong>{c.kpis.peak_open_pct}%</strong>
                </button>
              ))}
            </div>
          </section>
        )}
      </aside>

      <main className="main-stage">
        <header className="topbar">
          <div className="topbar-left">
            <button type="button" className="icon-btn" onClick={() => setSidebarOpen((s) => !s)}>
              {sidebarOpen ? <PanelLeftClose size={15} /> : <PanelLeftOpen size={15} />}
            </button>
            {result && (
              <>
                <span className={`pill-meta ${result.cached ? 'pill-ok' : 'pill-live'}`}>
                  <Zap size={12} /> {result.cached ? t.cachedTag : t.freshTag}
                </span>
                <span className="pill-meta">
                  <Activity size={12} /> {t.meshLabel}: {k?.amr_finest_grid} · Re {k?.reynolds_peak}
                </span>
                {tm && (
                  <span className="pill-meta">
                    <Timer size={12} /> {t.solveTime}: {tm.total}s (IBAMR {tm.ibamr_fsi_3d}s)
                  </span>
                )}
              </>
            )}
          </div>
          <div style={{ fontSize: 11, color: 'var(--muted)' }}>
            {result?.metrics.solver || 'IBAMR 3D IBFE + libMesh + SAMRAI AMR'}
          </div>
        </header>

        {k && (
          <div className="kpi-grid">
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiJet}</div>
              <div className="kpi-val">{k.peak_jet_velocity_ms} m/s</div>
              <div className="kpi-sub">Re = {k.reynolds_peak}</div>
            </div>
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiOpen}</div>
              <div className="kpi-val">{k.peak_open_pct}%</div>
              <div className="kpi-sub">Close {k.coaptation_close_pct}%</div>
            </div>
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiEOA}</div>
              <div className="kpi-val">{k.eoa_cm2} cm²</div>
              <div className="kpi-sub">D = {result?.metrics.params.annulus_diameter_mm} mm</div>
            </div>
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiDP}</div>
              <div className="kpi-val">{k.peak_dp_mmhg} mmHg</div>
              <div className="kpi-sub">Mean {k.mean_sys_dp_mmhg} mmHg</div>
            </div>
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiStress}</div>
              <div className="kpi-val">{k.peak_leaflet_stress_kpa} kPa</div>
              <div className="kpi-sub">Disp {k.peak_leaflet_disp_mm} mm</div>
            </div>
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiVort}</div>
              <div className="kpi-val">{k.peak_vorticity_s} s⁻¹</div>
              <div className="kpi-sub">Regurg {k.regurg_fraction_pct}%</div>
            </div>
          </div>
        )}

        <Valve3DViewer
          lang={lang}
          result={result}
          frames={frames}
          framesLoading={framesLoading}
          activeFrame={activeFrame}
          onChangeFrame={(idx) => {
            setPlaying(false);
            setActiveFrame(idx);
          }}
          playing={playing}
          onTogglePlay={() => setPlaying((p) => !p)}
          speed={speed}
          onChangeSpeed={setSpeed}
          fluidField={fluidField}
          leafletField={leafletField}
          palette={palette}
          showChamber={showChamber}
          wallOpacity={wallOpacity}
          cutaway={cutaway}
          onToggleCutaway={() => setCutaway((c) => !c)}
          showLong={showLong}
          showCross={showCross}
          showVortex={showVortex}
          showStreams={showStreams}
          showEdges={showEdges}
          solving={solving}
        />

        {result && (
          <ValveCharts
            lang={lang}
            metrics={result.metrics}
            activeFrame={activeFrame}
            onSelectFrame={(idx) => {
              setPlaying(false);
              setActiveFrame(idx);
            }}
          />
        )}
      </main>
    </div>
  );
};
