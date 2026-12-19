import React, { useMemo } from 'react';
import { TRANSLATIONS, type Lang } from '../i18n';
import type { ValveSimMetrics } from '../types';

interface Props {
  lang: Lang;
  metrics: ValveSimMetrics;
  activeFrame: number;
  onSelectFrame: (idx: number) => void;
}

export const ValveCharts: React.FC<Props> = ({ lang, metrics, activeFrame, onSelectFrame }) => {
  const t = TRANSLATIONS[lang];
  const { charts, num_frames } = metrics;

  const w = 520;
  const h = 230;
  const pad = { top: 22, right: 44, bottom: 32, left: 44 };
  const pw = w - pad.left - pad.right;
  const ph = h - pad.top - pad.bottom;

  const n = charts.t_phase.length;
  const xPos = (i: number) => pad.left + (i / Math.max(n - 1, 1)) * pw;

  const maxU = useMemo(() => Math.max(...charts.u_max_ms, 0.5) * 1.15, [charts.u_max_ms]);
  const maxOpen = 105;

  const dpMin = useMemo(() => Math.min(...charts.dp_mmhg, -5) * 1.15, [charts.dp_mmhg]);
  const dpMax = useMemo(() => Math.max(...charts.dp_mmhg, 10) * 1.15, [charts.dp_mmhg]);
  const maxVm = useMemo(() => Math.max(...charts.stress_kpa, 10) * 1.15, [charts.stress_kpa]);

  const toPath = (vals: number[], yMin: number, yMax: number) =>
    vals
      .map((v, i) => {
        const y = pad.top + ph - ((v - yMin) / Math.max(yMax - yMin, 1e-6)) * ph;
        return `${i === 0 ? 'M' : 'L'} ${xPos(i).toFixed(1)} ${y.toFixed(1)}`;
      })
      .join(' ');

  const activeX = xPos(Math.min(Math.max(activeFrame, 0), Math.max(n - 1, 0)));

  return (
    <section className="charts-card">
      <div className="section-title" style={{ justifyContent: 'space-between', flexWrap: 'wrap' }}>
        <span>{t.chartTitle}</span>
        <span style={{ fontSize: 11, color: 'var(--muted)', fontWeight: 400 }}>{t.chartSub}</span>
      </div>

      <div className="charts-grid">
        {/* Chart 1: Valve Opening % vs Peak Jet Velocity U_max (m/s) */}
        <svg viewBox={`0 0 ${w} ${h}`} style={{ width: '100%', background: '#070c18', borderRadius: 10, border: '1px solid var(--border)' }}>
          <line x1={pad.left} y1={pad.top + ph} x2={pad.left + pw} y2={pad.top + ph} stroke="#334155" />
          <line x1={pad.left} y1={pad.top} x2={pad.left} y2={pad.top + ph} stroke="#334155" />
          <line x1={pad.left + pw} y1={pad.top} x2={pad.left + pw} y2={pad.top + ph} stroke="#334155" />

          {[0, 0.25, 0.5, 0.75, 1].map((f) => {
            const yy = pad.top + ph * (1 - f);
            return (
              <g key={f}>
                <line x1={pad.left} y1={yy} x2={pad.left + pw} y2={yy} stroke="rgba(148,163,184,0.12)" strokeDasharray="3 3" />
                <text x={pad.left - 6} y={yy + 3} textAnchor="end" fontSize="9" fill="#fb7185">
                  {Math.round(f * maxOpen)}%
                </text>
                <text x={pad.left + pw + 6} y={yy + 3} textAnchor="start" fontSize="9" fill="#38bdf8">
                  {(f * maxU).toFixed(2)}
                </text>
              </g>
            );
          })}

          <path d={toPath(charts.open_pct, 0, maxOpen)} fill="none" stroke="#fb7185" strokeWidth="2.4" />
          <path d={toPath(charts.u_max_ms, 0, maxU)} fill="none" stroke="#38bdf8" strokeWidth="2.4" />

          <line x1={activeX} y1={pad.top} x2={activeX} y2={pad.top + ph} stroke="#facc15" strokeWidth="1.5" strokeDasharray="4 3" />

          {charts.t_phase.map((_, i) => (
            <rect
              key={i}
              x={xPos(i) - pw / Math.max(num_frames * 2, 2)}
              y={pad.top}
              width={pw / Math.max(num_frames, 1)}
              height={ph}
              fill="transparent"
              style={{ cursor: 'pointer' }}
              onClick={() => onSelectFrame(i)}
            />
          ))}

          <text x={pad.left} y={14} fontSize="10" fill="#fb7185" fontWeight="600">● Open %</text>
          <text x={pad.left + 70} y={14} fontSize="10" fill="#38bdf8" fontWeight="600">● Jet U_max (m/s)</text>
          <text x={w / 2} y={h - 6} textAnchor="middle" fontSize="9" fill="#94a3b8">
            {lang === 'zh' ? '心动周期归一化相位 t / T（点击可跳转该帧）' : 'Cardiac Cycle Phase t / T (click to scrub frame)'}
          </text>
        </svg>

        {/* Chart 2: Transvalvular Gradient ΔP (mmHg) vs Leaflet Von Mises Stress (kPa) */}
        <svg viewBox={`0 0 ${w} ${h}`} style={{ width: '100%', background: '#070c18', borderRadius: 10, border: '1px solid var(--border)' }}>
          <line x1={pad.left} y1={pad.top + ph} x2={pad.left + pw} y2={pad.top + ph} stroke="#334155" />
          <line x1={pad.left} y1={pad.top} x2={pad.left} y2={pad.top + ph} stroke="#334155" />
          <line x1={pad.left + pw} y1={pad.top} x2={pad.left + pw} y2={pad.top + ph} stroke="#334155" />

          {[0, 0.25, 0.5, 0.75, 1].map((f) => {
            const yy = pad.top + ph * (1 - f);
            const dpVal = dpMin + f * (dpMax - dpMin);
            return (
              <g key={f}>
                <line x1={pad.left} y1={yy} x2={pad.left + pw} y2={yy} stroke="rgba(148,163,184,0.12)" strokeDasharray="3 3" />
                <text x={pad.left - 6} y={yy + 3} textAnchor="end" fontSize="9" fill="#34d399">
                  {dpVal.toFixed(0)}
                </text>
                <text x={pad.left + pw + 6} y={yy + 3} textAnchor="start" fontSize="9" fill="#fbbf24">
                  {(f * maxVm).toFixed(1)}
                </text>
              </g>
            );
          })}

          {/* Zero ΔP reference line */}
          {dpMin < 0 && dpMax > 0 && (
            <line
              x1={pad.left}
              y1={pad.top + ph - ((0 - dpMin) / (dpMax - dpMin)) * ph}
              x2={pad.left + pw}
              y2={pad.top + ph - ((0 - dpMin) / (dpMax - dpMin)) * ph}
              stroke="rgba(52,211,153,0.35)"
              strokeDasharray="2 2"
            />
          )}

          <path d={toPath(charts.dp_mmhg, dpMin, dpMax)} fill="none" stroke="#34d399" strokeWidth="2.4" />
          <path d={toPath(charts.stress_kpa, 0, maxVm)} fill="none" stroke="#fbbf24" strokeWidth="2.4" />

          <line x1={activeX} y1={pad.top} x2={activeX} y2={pad.top + ph} stroke="#facc15" strokeWidth="1.5" strokeDasharray="4 3" />

          {charts.t_phase.map((_, i) => (
            <rect
              key={i}
              x={xPos(i) - pw / Math.max(num_frames * 2, 2)}
              y={pad.top}
              width={pw / Math.max(num_frames, 1)}
              height={ph}
              fill="transparent"
              style={{ cursor: 'pointer' }}
              onClick={() => onSelectFrame(i)}
            />
          ))}

          <text x={pad.left} y={14} fontSize="10" fill="#34d399" fontWeight="600">● Transvalvular ΔP (mmHg)</text>
          <text x={pad.left + 150} y={14} fontSize="10" fill="#fbbf24" fontWeight="600">● Leaflet Stress (kPa)</text>
          <text x={w / 2} y={h - 6} textAnchor="middle" fontSize="9" fill="#94a3b8">
            {lang === 'zh' ? '跨瓣压差反转驱动舒张闭合 & 峰值组织应力' : 'Gradient Reversal Drives Closure & Peak Leaflet Stress'}
          </text>
        </svg>
      </div>
    </section>
  );
};
