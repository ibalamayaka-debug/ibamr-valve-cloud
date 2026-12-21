import React, { useEffect, useRef, useState } from 'react';
import '@kitware/vtk.js/Rendering/Profiles/Geometry';
import vtkGenericRenderWindow from '@kitware/vtk.js/Rendering/Misc/GenericRenderWindow';
import vtkXMLPolyDataReader from '@kitware/vtk.js/IO/XML/XMLPolyDataReader';
import vtkPolyData from '@kitware/vtk.js/Common/DataModel/PolyData';
import vtkMapper from '@kitware/vtk.js/Rendering/Core/Mapper';
import vtkActor from '@kitware/vtk.js/Rendering/Core/Actor';
import vtkColorTransferFunction from '@kitware/vtk.js/Rendering/Core/ColorTransferFunction';
import { ColorMode, ScalarMode } from '@kitware/vtk.js/Rendering/Core/Mapper/Constants';
import { Compass, Layers, Pause, Play, Scissors, SkipBack, SkipForward } from 'lucide-react';
import { TRANSLATIONS, type Lang } from '../i18n';
import type { FluidFieldId, LeafletFieldId, PaletteId, ValveFrameData, ValveSimResponse } from '../types';

interface Props {
  lang: Lang;
  result: ValveSimResponse | null;
  frames: ValveFrameData[];
  framesLoading: boolean;
  activeFrame: number;
  onChangeFrame: (idx: number) => void;
  playing: boolean;
  onTogglePlay: () => void;
  speed: number;
  onChangeSpeed: (spd: number) => void;
  fluidField: FluidFieldId;
  leafletField: LeafletFieldId;
  palette: PaletteId;
  showChamber: boolean;
  wallOpacity: number;
  cutaway: boolean;
  onToggleCutaway: () => void;
  showLong: boolean;
  showCross: boolean;
  showVortex: boolean;
  showStreams: boolean;
  showEdges: boolean;
  solving: boolean;
}

type RGB = [number, number, number];
const CARDIAC_STOPS: Array<[number, RGB]> = [
  [0.0, [20, 32, 92]],
  [0.25, [14, 116, 144]],
  [0.50, [234, 88, 12]],
  [0.76, [239, 68, 68]],
  [0.92, [251, 191, 36]],
  [1.0, [255, 250, 210]],
];
const COOLWARM_STOPS: Array<[number, RGB]> = [
  [0.0, [48, 86, 200]],
  [0.25, [110, 168, 240]],
  [0.50, [225, 228, 234]],
  [0.75, [238, 130, 90]],
  [1.0, [185, 28, 28]],
];
const VIRIDIS_STOPS: Array<[number, RGB]> = [
  [0.0, [68, 1, 84]],
  [0.25, [59, 82, 139]],
  [0.50, [33, 145, 140]],
  [0.75, [94, 201, 98]],
  [1.0, [253, 231, 37]],
];

const PALETTE_CSS: Record<PaletteId, string> = {
  cardiac: 'linear-gradient(90deg, #14205c 0%, #0e7490 25%, #ea580c 50%, #ef4444 76%, #fbbf24 92%, #fffad2 100%)',
  coolwarm: 'linear-gradient(90deg, #3056c8 0%, #6ea8f0 25%, #e1e4ea 50%, #ee825a 75%, #b91c1c 100%)',
  viridis: 'linear-gradient(90deg, #440154 0%, #3b528b 25%, #21918c 50%, #5ec962 75%, #fde725 100%)',
};

function applyCtf(ctf: ReturnType<typeof vtkColorTransferFunction.newInstance>, stops: Array<[number, RGB]>, lo: number, hi: number) {
  ctf.removeAllPoints();
  const span = Math.max(hi - lo, 1e-6);
  for (const [f, rgb] of stops) {
    ctf.addRGBPoint(lo + f * span, rgb[0] / 255, rgb[1] / 255, rgb[2] / 255);
  }
}

const TEXT_ENCODER = new TextEncoder();

function parseVtp(xmlStr: string) {
  if (!xmlStr || !xmlStr.trim() || /NumberOfPoints="0"/.test(xmlStr)) {
    return vtkPolyData.newInstance();
  }
  try {
    const reader = vtkXMLPolyDataReader.newInstance();
    const bytes = TEXT_ENCODER.encode(xmlStr);
    const buf = bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength);
    reader.parseAsArrayBuffer(buf);
    return reader.getOutputData(0) || vtkPolyData.newInstance();
  } catch (err) {
    console.warn('parseVtp failed:', err);
    return vtkPolyData.newInstance();
  }
}

function clipChamberHalf(src: ReturnType<typeof vtkPolyData.newInstance>) {
  const pts = src?.getPoints?.();
  const polys = src?.getPolys?.();
  if (!pts || !polys) return src;
  const pArr = pts.getData();
  const conn = polys.getData();
  if (!pArr || !conn || conn.length === 0) return src;
  const keep: number[] = [];
  let i = 0;
  while (i < conn.length) {
    const n = conn[i];
    if (n === 3) {
      const a = conn[i + 1], b = conn[i + 2], c = conn[i + 3];
      const zMean = (pArr[a * 3 + 2] + pArr[b * 3 + 2] + pArr[c * 3 + 2]) / 3;
      if (zMean <= 0.4) {
        keep.push(3, a, b, c);
      }
    }
    i += n + 1;
  }
  const out = vtkPolyData.newInstance();
  out.setPoints(pts);
  out.getPolys().setData(new Uint32Array(keep));
  const pdata = src.getPointData();
  for (let k = 0; k < pdata.getNumberOfArrays(); k++) {
    const arr = pdata.getArrayByIndex(k);
    if (arr) out.getPointData().addArray(arr);
  }
  const normals = pdata.getNormals();
  if (normals) out.getPointData().setNormals(normals);
  return out;
}

export const Valve3DViewer: React.FC<Props> = ({
  lang,
  result,
  frames,
  framesLoading,
  activeFrame,
  onChangeFrame,
  playing,
  onTogglePlay,
  speed,
  onChangeSpeed,
  fluidField,
  leafletField,
  palette,
  showChamber,
  wallOpacity,
  cutaway,
  onToggleCutaway,
  showLong,
  showCross,
  showVortex,
  showStreams,
  showEdges,
  solving,
}) => {
  const t = TRANSLATIONS[lang];
  const hostRef = useRef<HTMLDivElement | null>(null);
  const grwRef = useRef<ReturnType<typeof vtkGenericRenderWindow.newInstance> | null>(null);

  const actorsRef = useRef<{
    leaflets: ReturnType<typeof vtkActor.newInstance>;
    leafletsMap: ReturnType<typeof vtkMapper.newInstance>;
    chamber: ReturnType<typeof vtkActor.newInstance>;
    chamberMap: ReturnType<typeof vtkMapper.newInstance>;
    sliceLong: ReturnType<typeof vtkActor.newInstance>;
    sliceLongMap: ReturnType<typeof vtkMapper.newInstance>;
    sliceCross: ReturnType<typeof vtkActor.newInstance>;
    sliceCrossMap: ReturnType<typeof vtkMapper.newInstance>;
    vortex: ReturnType<typeof vtkActor.newInstance>;
    vortexMap: ReturnType<typeof vtkMapper.newInstance>;
    streams: ReturnType<typeof vtkActor.newInstance>;
    streamsMap: ReturnType<typeof vtkMapper.newInstance>;
    ctfFluid: ReturnType<typeof vtkColorTransferFunction.newInstance>;
    ctfLeaf: ReturnType<typeof vtkColorTransferFunction.newInstance>;
  } | null>(null);

  const parsedFramesRef = useRef<
    Array<{
      leaflets: any;
      chamberFull: any;
      chamberCut: any;
      sliceLong: any;
      sliceCross: any;
      vortex: any;
      streams: any;
    }>
  >([]);

  const [rangeFluid, setRangeFluid] = useState<[number, number]>([0, 1.5]);
  const [rangeLeaf, setRangeLeaf] = useState<[number, number]>([0, 50]);
  const camInitDoneRef = useRef<string>('');

  // Initialize single WebGL render window once
  useEffect(() => {
    const el = hostRef.current;
    if (!el) return;
    const grw = vtkGenericRenderWindow.newInstance({ background: [0.02, 0.035, 0.075] });
    grw.setContainer(el);
    grw.resize();
    grwRef.current = grw;

    const ren = grw.getRenderer();
    const ctfFluid = vtkColorTransferFunction.newInstance();
    const ctfLeaf = vtkColorTransferFunction.newInstance();

    const makeLayer = (opacity = 1.0, scalarMode: 'point' | 'none' = 'point', ctf = ctfFluid) => {
      const mapper = vtkMapper.newInstance();
      if (scalarMode === 'point') {
        mapper.setScalarMode(ScalarMode.USE_POINT_FIELD_DATA);
        mapper.setColorMode(ColorMode.MAP_SCALARS);
        mapper.setLookupTable(ctf);
        mapper.setUseLookupTableScalarRange(true);
      } else {
        mapper.setScalarVisibility(false);
      }
      const actor = vtkActor.newInstance();
      actor.setMapper(mapper);
      actor.getProperty().setOpacity(opacity);
      ren.addActor(actor);
      return [actor, mapper] as const;
    };

    const [leaflets, leafletsMap] = makeLayer(1.0, 'point', ctfLeaf);
    leaflets.getProperty().setAmbient(0.28);
    leaflets.getProperty().setDiffuse(0.75);
    leaflets.getProperty().setSpecular(0.32);
    leaflets.getProperty().setSpecularPower(26);

    const [chamber, chamberMap] = makeLayer(0.35, 'none');
    chamber.getProperty().setColor(0.88, 0.38, 0.44);
    chamber.getProperty().setAmbient(0.22);
    chamber.getProperty().setSpecular(0.25);

    const [sliceLong, sliceLongMap] = makeLayer(0.92, 'point', ctfFluid);
    const [sliceCross, sliceCrossMap] = makeLayer(0.90, 'point', ctfFluid);

    const [vortex, vortexMap] = makeLayer(0.45, 'none');
    vortex.getProperty().setColor(0.18, 0.85, 0.92);
    vortex.getProperty().setAmbient(0.35);

    const [streams, streamsMap] = makeLayer(0.92, 'point', ctfFluid);
    streams.getProperty().setLineWidth(2.2);

    actorsRef.current = {
      leaflets,
      leafletsMap,
      chamber,
      chamberMap,
      sliceLong,
      sliceLongMap,
      sliceCross,
      sliceCrossMap,
      vortex,
      vortexMap,
      streams,
      streamsMap,
      ctfFluid,
      ctfLeaf,
    };

    const ro = new ResizeObserver(() => grw.resize());
    ro.observe(el);

    return () => {
      ro.disconnect();
      grw.delete();
      grwRef.current = null;
      actorsRef.current = null;
    };
  }, []);

  // Pre-parse VTP frames when a new case finishes loading
  useEffect(() => {
    if (!frames || frames.length === 0) {
      parsedFramesRef.current = [];
      return;
    }
    parsedFramesRef.current = frames.map((fr) => {
      const chFull = parseVtp(fr.vtps.chamber);
      return {
        leaflets: parseVtp(fr.vtps.leaflets),
        chamberFull: chFull,
        chamberCut: clipChamberHalf(chFull),
        sliceLong: parseVtp(fr.vtps.slice_long),
        sliceCross: parseVtp(fr.vtps.slice_cross),
        vortex: parseVtp(fr.vtps.vortex),
        streams: parseVtp(fr.vtps.streamlines),
      };
    });
  }, [frames]);

  // Compute global min/max across all frames for shared consistent colorbars
  useEffect(() => {
    const parsed = parsedFramesRef.current;
    if (parsed.length === 0) return;

    let fLo = Infinity, fHi = -Infinity;
    let lLo = Infinity, lHi = -Infinity;
    for (const pf of parsed) {
      const fa = pf.sliceLong.getPointData().getArrayByName(fluidField);
      if (fa) {
        const [a, b] = fa.getRange();
        fLo = Math.min(fLo, a);
        fHi = Math.max(fHi, b);
      }
      const la = pf.leaflets.getPointData().getArrayByName(leafletField);
      if (la) {
        const [a, b] = la.getRange();
        lLo = Math.min(lLo, a);
        lHi = Math.max(lHi, b);
      }
    }
    if (!Number.isFinite(fLo) || fHi <= fLo) {
      fLo = 0;
      fHi = 1;
    }
    if (!Number.isFinite(lLo) || lHi <= lLo) {
      lLo = 0;
      lHi = 10;
    }
    setRangeFluid([fLo, fHi]);
    setRangeLeaf([lLo, lHi]);

    const acts = actorsRef.current;
    if (acts) {
      const stops = palette === 'coolwarm' ? COOLWARM_STOPS : palette === 'viridis' ? VIRIDIS_STOPS : CARDIAC_STOPS;
      applyCtf(acts.ctfFluid, stops, fLo, fHi);
      applyCtf(acts.ctfLeaf, CARDIAC_STOPS, lLo, lHi);
    }
  }, [frames, fluidField, leafletField, palette]);

  // Bind current frame PolyData & display flags without resetting user camera
  useEffect(() => {
    const grw = grwRef.current;
    const acts = actorsRef.current;
    const parsed = parsedFramesRef.current;
    if (!grw || !acts || parsed.length === 0) return;

    const pf = parsed[Math.min(Math.max(activeFrame, 0), parsed.length - 1)];

    acts.leafletsMap.setInputData(pf.leaflets);
    acts.leafletsMap.setColorByArrayName(leafletField);
    acts.leafletsMap.setScalarRange(rangeLeaf[0], rangeLeaf[1]);
    acts.leaflets.getProperty().setEdgeVisibility(showEdges);

    acts.chamberMap.setInputData(cutaway ? pf.chamberCut : pf.chamberFull);
    acts.chamber.setVisibility(showChamber);
    acts.chamber.getProperty().setOpacity(wallOpacity);
    acts.chamber.getProperty().setEdgeVisibility(showEdges);

    acts.sliceLongMap.setInputData(pf.sliceLong);
    acts.sliceLongMap.setColorByArrayName(fluidField);
    acts.sliceLongMap.setScalarRange(rangeFluid[0], rangeFluid[1]);
    acts.sliceLong.setVisibility(showLong);

    acts.sliceCrossMap.setInputData(pf.sliceCross);
    acts.sliceCrossMap.setColorByArrayName(fluidField);
    acts.sliceCrossMap.setScalarRange(rangeFluid[0], rangeFluid[1]);
    acts.sliceCross.setVisibility(showCross);

    acts.vortexMap.setInputData(pf.vortex);
    acts.vortex.setVisibility(showVortex && (pf.vortex?.getNumberOfPolys?.() ?? 0) > 0);

    acts.streamsMap.setInputData(pf.streams);
    acts.streamsMap.setColorByArrayName(fluidField === 'Vorticity_s' || fluidField === 'p_mmhg' ? fluidField : 'U_mag');
    acts.streamsMap.setScalarRange(rangeFluid[0], rangeFluid[1]);
    acts.streams.setVisibility(showStreams && (pf.streams?.getNumberOfLines?.() ?? 0) > 0);

    const caseId = result?.case_key || '';
    if (caseId && camInitDoneRef.current !== caseId) {
      camInitDoneRef.current = caseId;
      const ren = grw.getRenderer();
      ren.resetCamera();
      const cam = ren.getActiveCamera();
      const fp = cam.getFocalPoint();
      const d = cam.getDistance();
      cam.setPosition(fp[0] + 0.15 * d, fp[1] - 0.55 * d, fp[2] + 0.85 * d);
      cam.setViewUp(0, 1, 0);
      ren.resetCameraClippingRange();
    }

    grw.getRenderWindow().render();
  }, [
    activeFrame,
    frames,
    result?.case_key,
    fluidField,
    leafletField,
    rangeFluid,
    rangeLeaf,
    palette,
    showChamber,
    wallOpacity,
    cutaway,
    showLong,
    showCross,
    showVortex,
    showStreams,
    showEdges,
  ]);

  const setCameraPreset = (preset: 'iso' | 'front' | 'valve_end') => {
    const grw = grwRef.current;
    if (!grw) return;
    const ren = grw.getRenderer();
    ren.resetCamera();
    const cam = ren.getActiveCamera();
    const fp = cam.getFocalPoint();
    const d = cam.getDistance();
    if (preset === 'front') {
      cam.setPosition(fp[0], fp[1], fp[2] + d);
      cam.setViewUp(0, 1, 0);
    } else if (preset === 'valve_end') {
      // Looking axially straight into the 3-cusp aortic or bileaflet mitral orifice opening/closing!
      cam.setPosition(fp[0] + 1.15 * d, fp[1] + 0.05 * d, fp[2] + 0.05 * d);
      cam.setViewUp(0, 1, 0);
    } else {
      cam.setPosition(fp[0] + 0.15 * d, fp[1] - 0.55 * d, fp[2] + 0.85 * d);
      cam.setViewUp(0, 1, 0);
    }
    ren.resetCameraClippingRange();
    grw.getRenderWindow().render();
  };

  const curFrameStats = frames[activeFrame]?.stats;
  const totalFrames = Math.max(frames.length, 1);
  const phaseFrac = activeFrame / Math.max(totalFrames - 1, 1);
  const phaseName = phaseFrac <= 0.55 ? t.phaseSystole : t.phaseDiastole;

  return (
    <div className="viewer-card">
      <div className="vtk-wrap">
        <div ref={hostRef} className="vtk-canvas-host" />

        <div className="viewer-hud-top">
          <div className="hud-badge">
            <strong>{curFrameStats ? `Frame ${activeFrame + 1}/${frames.length}` : 'IBAMR 3D IBFE'}</strong>
            {curFrameStats && (
              <>
                {' · '}Open <strong>{curFrameStats.open_pct}%</strong>
                {' · '}Jet <strong>{curFrameStats.u_max_ms} m/s</strong>
                {' · '}Stress <strong>{curFrameStats.stress_max_kpa} kPa</strong>
              </>
            )}
          </div>
          <div className="cam-btns">
            <button type="button" onClick={onToggleCutaway}>
              <Scissors size={11} style={{ marginRight: 4, verticalAlign: -1 }} />
              {cutaway ? (lang === 'zh' ? '半剖透视' : 'Cutaway') : lang === 'zh' ? '完整血管' : 'Full Wall'}
            </button>
            <button type="button" onClick={() => setCameraPreset('iso')}>
              <Compass size={11} style={{ marginRight: 4, verticalAlign: -1 }} />
              3D Iso
            </button>
            <button type="button" onClick={() => setCameraPreset('front')}>
              {lang === 'zh' ? '纵剖正视' : 'Long View'}
            </button>
            <button type="button" onClick={() => setCameraPreset('valve_end')}>
              <Layers size={11} style={{ marginRight: 4, verticalAlign: -1 }} />
              {lang === 'zh' ? '瓣口轴视' : 'Orifice View'}
            </button>
          </div>
        </div>

        <div className="colorbar-hud">
          <div style={{ display: 'flex', justifyContent: 'space-between', fontWeight: 600 }}>
            <span>{fluidField === 'U_mag' ? 'Jet Velocity [m/s]' : fluidField === 'Vorticity_s' ? 'Vorticity [s⁻¹]' : 'Pressure [mmHg]'}</span>
          </div>
          <div className="cbar-grad" style={{ background: PALETTE_CSS[palette] }} />
          <div className="cbar-ticks">
            <span>{rangeFluid[0].toFixed(2)}</span>
            <span>{((rangeFluid[0] + rangeFluid[1]) * 0.5).toFixed(2)}</span>
            <span>{rangeFluid[1].toFixed(2)}</span>
          </div>
          <div style={{ marginTop: 6, fontWeight: 600 }}>
            {leafletField === 'Stress_kpa' ? 'Leaflet Stress [kPa]' : leafletField === 'Disp_mm' ? 'Leaflet Disp [mm]' : 'Leaflet Partition'}
          </div>
          <div className="cbar-grad" style={{ background: PALETTE_CSS.cardiac }} />
          <div className="cbar-ticks">
            <span>{rangeLeaf[0].toFixed(1)}</span>
            <span>{rangeLeaf[1].toFixed(1)}</span>
          </div>
        </div>

        {(framesLoading || solving) && (
          <div className="viewer-loading">
            <div style={{ fontSize: 14, fontWeight: 600 }}>
              {solving ? t.runningBtn : t.loadingScene}
            </div>
            <div style={{ fontSize: 12, color: 'var(--muted)' }}>{t.loadingSub}</div>
          </div>
        )}
      </div>

      {/* Cardiac Cycle Timeline Scrubber */}
      <div className="timeline-bar">
        <button type="button" className="play-btn" onClick={onTogglePlay} disabled={frames.length === 0}>
          {playing ? <Pause size={14} /> : <Play size={14} />}
          {playing ? t.phasePause : t.phasePlay}
        </button>

        <button
          type="button"
          className="icon-btn"
          onClick={() => onChangeFrame((activeFrame - 1 + totalFrames) % totalFrames)}
          disabled={frames.length === 0}
        >
          <SkipBack size={14} />
        </button>
        <button
          type="button"
          className="icon-btn"
          onClick={() => onChangeFrame((activeFrame + 1) % totalFrames)}
          disabled={frames.length === 0}
        >
          <SkipForward size={14} />
        </button>

        <div className="phase-track">
          <div className="phase-meta">
            <span>
              {t.phaseLabel}: <strong>{(phaseFrac * 100).toFixed(0)}%</strong> ·{' '}
              <span style={{ color: phaseFrac <= 0.55 ? '#fb7185' : '#38bdf8' }}>{phaseName}</span>
            </span>
            <span>
              Frame {activeFrame + 1} / {frames.length || 16}
            </span>
          </div>
          <input
            type="range"
            min={0}
            max={Math.max(frames.length - 1, 0)}
            value={activeFrame}
            onChange={(e) => onChangeFrame(Number(e.target.value))}
          />
        </div>

        <div className="speed-pills">
          {[0.5, 1, 2].map((s) => (
            <button key={s} type="button" className={speed === s ? 'active' : ''} onClick={() => onChangeSpeed(s)}>
              {s}×
            </button>
          ))}
        </div>
      </div>
    </div>
  );
};
