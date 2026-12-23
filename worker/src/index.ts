export interface Env {
  IBAMR_VALVE_KV: KVNamespace;
  RATE_LIMIT_KV: KVNamespace;
  COMPUTE_BASE_URL?: string;
  COMPUTE_AUTH_TOKEN?: string;
  ALLOWED_ORIGIN: string;
  MAX_RUNS_PER_IP_PER_HOUR: string;
  ASSETS?: Fetcher;
}

interface ValveSimParams {
  anatomy:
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
  annulus_diameter_mm: number;
  leaflet_modulus_kpa: number;
  driving_dp_mmhg: number;
  heart_rate_bpm: number;
  blood_viscosity_mpas: number;
}

const VALID_FILES = new Set([
  'metrics.json',
  'bundle_0.json',
  'bundle_1.json',
  'bundle_2.json',
  'bundle_3.json',
]);

function corsHeaders(env: Env): Record<string, string> {
  return {
    'Access-Control-Allow-Origin': env.ALLOWED_ORIGIN || '*',
    'Access-Control-Allow-Methods': 'GET, POST, OPTIONS',
    'Access-Control-Allow-Headers': 'Content-Type, Authorization',
  };
}

function jsonResp(data: unknown, status: number, env: Env): Response {
  return new Response(JSON.stringify(data), {
    status,
    headers: { 'Content-Type': 'application/json; charset=utf-8', ...corsHeaders(env) },
  });
}

function normalize(raw: Partial<ValveSimParams>): ValveSimParams {
  const aRaw = String(raw.anatomy ?? 'aortic_tricuspid').toLowerCase().trim();
  const anatomy: ValveSimParams['anatomy'] =
    aRaw === 'bicuspid_aortic'
      ? 'bicuspid_aortic'
      : aRaw === 'tavr_bioprosthetic'
        ? 'tavr_bioprosthetic'
        : aRaw === 'mechanical_bileaflet'
          ? 'mechanical_bileaflet'
          : aRaw === 'pulmonary_tricuspid'
            ? 'pulmonary_tricuspid'
            : aRaw === 'tricuspid_valve'
              ? 'tricuspid_valve'
              : aRaw === 'venous_bileaflet'
                ? 'venous_bileaflet'
                : aRaw === 'quadricuspid_aortic'
                  ? 'quadricuspid_aortic'
                  : aRaw === 'marfan_root_aneurysm'
                    ? 'marfan_root_aneurysm'
                    : aRaw === 'unicuspid_aortic'
                      ? 'unicuspid_aortic'
                      : aRaw === 'mitral_annuloplasty_ring'
                        ? 'mitral_annuloplasty_ring'
                        : aRaw === 'aortic_root_david'
                          ? 'aortic_root_david'
                          : aRaw === 'ebstein_tricuspid'
                            ? 'ebstein_tricuspid'
                            : aRaw === 'mitraclip_double_orifice'
                              ? 'mitraclip_double_orifice'
                              : aRaw === 'ozaki_neocuspidization'
                                ? 'ozaki_neocuspidization'
                                : aRaw === 'ross_pulmonary_autograft'
                                  ? 'ross_pulmonary_autograft'
                                  : aRaw === 'transcatheter_tmvr_valve'
                                    ? 'transcatheter_tmvr_valve'
                                    : aRaw === 'valve_in_valve_tavr'
                                      ? 'valve_in_valve_tavr'
                                      : aRaw === 'melody_tpvr_conduit'
                                        ? 'melody_tpvr_conduit'
                                        : aRaw === 'mitral_bileaflet'
                  ? 'mitral_bileaflet'
                  : aRaw === 'lv_chamber'
                    ? 'lv_chamber'
                    : 'aortic_tricuspid';
  const annulus_diameter_mm = Number(Math.min(Math.max(Number(raw.annulus_diameter_mm ?? 24.0), 18.0), 34.0).toFixed(1));
  const leaflet_modulus_kpa = Number(Math.min(Math.max(Number(raw.leaflet_modulus_kpa ?? 55), 25), 450).toFixed(0));
  const driving_dp_mmhg = Number(Math.min(Math.max(Number(raw.driving_dp_mmhg ?? 65), 20), 120).toFixed(0));
  const heart_rate_bpm = Number(Math.min(Math.max(Number(raw.heart_rate_bpm ?? 72), 50), 120).toFixed(0));
  const blood_viscosity_mpas = Number(Math.min(Math.max(Number(raw.blood_viscosity_mpas ?? 3.5), 2.5), 6.0).toFixed(1));
  return {
    anatomy,
    annulus_diameter_mm,
    leaflet_modulus_kpa,
    driving_dp_mmhg,
    heart_rate_bpm,
    blood_viscosity_mpas,
  };
}

async function caseKeyOf(p: ValveSimParams): Promise<string> {
  const canonical =
    `ibamr3d1|a=${p.anatomy}|d=${p.annulus_diameter_mm.toFixed(1)}|e=${p.leaflet_modulus_kpa.toFixed(0)}|` +
    `dp=${p.driving_dp_mmhg.toFixed(0)}|hr=${p.heart_rate_bpm.toFixed(0)}|mu=${p.blood_viscosity_mpas.toFixed(1)}`;
  const digest = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(canonical));
  return Array.from(new Uint8Array(digest))
    .map((b) => b.toString(16).padStart(2, '0'))
    .join('')
    .slice(0, 16);
}

function buildUrls(caseKey: string) {
  return {
    metrics: `/api/results/${caseKey}/metrics.json`,
    bundles: [
      `/api/results/${caseKey}/bundle_0.json`,
      `/api/results/${caseKey}/bundle_1.json`,
      `/api/results/${caseKey}/bundle_2.json`,
      `/api/results/${caseKey}/bundle_3.json`,
    ],
  };
}

export default {
  async fetch(request: Request, env: Env): Promise<Response> {
    if (request.method === 'OPTIONS') {
      return new Response(null, { status: 204, headers: corsHeaders(env) });
    }

    const url = new URL(request.url);
    const path = url.pathname;

    if (!path.startsWith('/api/')) {
      if (env.ASSETS) return env.ASSETS.fetch(request);
      return new Response('Not Found', { status: 404 });
    }

    if (path === '/api/health') {
      return jsonResp(
        {
          status: 'ok',
          service: 'ibamr-valve-cloud',
          solver: 'IBAMR 3D (IBFEMethod + libMesh HEX8 + INSStaggered SAMRAI AMR)',
          compute_configured: Boolean(env.COMPUTE_BASE_URL),
        },
        200,
        env
      );
    }

    if (path === '/api/cases' && request.method === 'GET') {
      const raw = await env.IBAMR_VALVE_KV.get('index:cases');
      const kvList: Array<{ case_key: string }> = raw ? JSON.parse(raw) : [];
      let staticList: Array<{ case_key: string }> = [];
      if (env.ASSETS) {
        try {
          const sr = await env.ASSETS.fetch(new Request(new URL('/precomputed/index.json', request.url)));
          if (sr.ok) staticList = (await sr.json()) as Array<{ case_key: string }>;
        } catch {}
      }
      const seen = new Set(staticList.map((x) => x.case_key));
      return jsonResp({ cases: [...staticList, ...kvList.filter((x) => !seen.has(x.case_key))] }, 200, env);
    }

    const resMatch = path.match(/^\/api\/results\/([a-f0-9]{16})\/([a-z0-9_.-]+)$/);
    if (resMatch && (request.method === 'GET' || request.method === 'HEAD')) {
      const [, caseKey, fname] = resMatch;
      if (!VALID_FILES.has(fname)) return jsonResp({ error: 'Invalid file' }, 400, env);
      let val = await env.IBAMR_VALVE_KV.get(`case:${caseKey}:${fname}`);
      if (!val && env.ASSETS) {
        try {
          const ar = await env.ASSETS.fetch(new Request(new URL(`/precomputed/${caseKey}/${fname}`, request.url)));
          if (ar.ok) val = await ar.text();
        } catch {}
      }
      if (!val) return jsonResp({ error: 'Not found in KV or Edge Assets' }, 404, env);
      return new Response(request.method === 'HEAD' ? null : val, {
        status: 200,
        headers: {
          'Content-Type': 'application/json; charset=utf-8',
          'Cache-Control': 'public, max-age=31536000, immutable',
          ...corsHeaders(env),
        },
      });
    }

    if (path === '/api/simulate' && request.method === 'POST') {
      let body: Partial<ValveSimParams> & { force?: boolean } = {};
      try {
        body = (await request.json()) as Partial<ValveSimParams> & { force?: boolean };
      } catch {
        return jsonResp({ error: 'Invalid JSON body' }, 400, env);
      }

      const params = normalize(body);
      const caseKey = await caseKeyOf(params);

      if (!body.force) {
        let cachedRaw = await env.IBAMR_VALVE_KV.get(`case:${caseKey}:metrics.json`);
        if (!cachedRaw && env.ASSETS) {
          try {
            const ar = await env.ASSETS.fetch(new Request(new URL(`/precomputed/${caseKey}/metrics.json`, request.url)));
            if (ar.ok) cachedRaw = await ar.text();
          } catch {}
        }
        if (cachedRaw) {
          return jsonResp(
            {
              status: 'ok',
              cached: true,
              backend: 'cloudflare-kv-cache',
              case_key: caseKey,
              metrics: JSON.parse(cachedRaw),
              urls: buildUrls(caseKey),
            },
            200,
            env
          );
        }
      }

      if (!env.COMPUTE_BASE_URL) return jsonResp({ error: 'COMPUTE_BASE_URL missing' }, 503, env);

      const ip = request.headers.get('CF-Connecting-IP') || 'anon';
      const hourBucket = Math.floor(Date.now() / 3600000);
      const rlKey = `rl:ibamr:${ip}:${hourBucket}`;
      const limit = Math.max(1, parseInt(env.MAX_RUNS_PER_IP_PER_HOUR || '30', 10));
      const used = parseInt((await env.RATE_LIMIT_KV.get(rlKey)) || '0', 10);
      if (used >= limit) return jsonResp({ error: `Hourly cloud quota reached (${limit}/hr).` }, 429, env);

      const base = env.COMPUTE_BASE_URL.replace(/\/$/, '');
      const headers: Record<string, string> = { 'Content-Type': 'application/json' };
      if (env.COMPUTE_AUTH_TOKEN) headers['Authorization'] = `Bearer ${env.COMPUTE_AUTH_TOKEN}`;

      const modalRes = await fetch(`${base}/simulate`, {
        method: 'POST',
        headers,
        body: JSON.stringify(params),
      });
      if (!modalRes.ok) {
        const errText = await modalRes.text();
        return jsonResp({ error: `IBAMR Cloud FSI failed (${modalRes.status}): ${errText.slice(0, 600)}` }, 502, env);
      }

      const payload = (await modalRes.json()) as {
        metrics: { case_key?: string } & Record<string, unknown>;
        bundles: Record<string, unknown>;
      };

      try {
        const writes: Promise<void>[] = [
          env.IBAMR_VALVE_KV.put(`case:${caseKey}:metrics.json`, JSON.stringify(payload.metrics)),
        ];
        for (const [bname, bdata] of Object.entries(payload.bundles || {})) {
          if (VALID_FILES.has(bname) && bdata) {
            writes.push(env.IBAMR_VALVE_KV.put(`case:${caseKey}:${bname}`, JSON.stringify(bdata)));
          }
        }
        await Promise.all(writes);

        const idxRaw = await env.IBAMR_VALVE_KV.get('index:cases');
        const idxList: Array<{ case_key: string }> = idxRaw ? JSON.parse(idxRaw) : [];
        const updated = [payload.metrics as { case_key: string }, ...idxList.filter((x) => x.case_key !== caseKey)].slice(0, 48);
        await Promise.all([
          env.IBAMR_VALVE_KV.put('index:cases', JSON.stringify(updated)),
          env.RATE_LIMIT_KV.put(rlKey, String(used + 1), { expirationTtl: 3900 }),
        ]);
      } catch {}

      return jsonResp(
        {
          status: 'ok',
          cached: false,
          backend: 'modal-ibamr-ibfe-3d',
          case_key: caseKey,
          metrics: payload.metrics,
          urls: buildUrls(caseKey),
        },
        200,
        env
      );
    }

    return jsonResp({ error: 'Not found' }, 404, env);
  },
};
