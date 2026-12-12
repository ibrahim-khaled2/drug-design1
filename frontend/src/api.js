export const BASE = import.meta.env.VITE_API_URL || "/api";

const url = (path) => `${BASE.replace(/\/$/, "")}${path}`;

async function request(path, options) {
  return requestUrl(url(path), options);
}

async function requestUrl(target, options) {
  let response;
  try {
    response = await fetch(target, options);
  } catch (error) {
    throw new Error(`Could not reach the API: ${error?.message || "network error"}`);
  }
  let body = null;
  if (typeof response.text === "function") {
    const raw = await response.text();
    if (raw) {
      try { body = JSON.parse(raw); } catch { body = raw; }
    }
  } else if (typeof response.json === "function") {
    try { body = await response.json(); } catch { body = null; }
  }
  if (!response.ok) {
    const detail = body && typeof body === "object" ? body.detail : null;
    const message = typeof detail === "string"
      ? detail
      : detail && typeof detail.detail === "string"
        ? detail.detail
        : detail && typeof detail.error === "string"
          ? detail.error
          : body && typeof body.error === "string"
            ? body.error
            : typeof body === "string" && body.trim()
              ? body
              : `Request failed (${response.status} ${response.statusText})`;
    throw new Error(message);
  }
  return body;
}

const query = (values = {}) => {
  const params = new URLSearchParams();
  Object.entries(values).forEach(([key, value]) => {
    if (value !== undefined && value !== null && value !== "") params.set(key, String(value));
  });
  const result = params.toString();
  return result ? `?${result}` : "";
};

const json = (body) => ({
  method: "POST",
  headers: { "Content-Type": "application/json" },
  body: JSON.stringify(body),
});

export const fetchStats = async () => request("/stats");
export const fetchTargets = async (params = {}) => request(`/proteins${query(params)}`);
export const fetchTarget = async (chemblId) => request(`/proteins/${encodeURIComponent(chemblId)}`);
export const fetchTopLigands = async (chemblId, limit = 20) => request(`/proteins/${encodeURIComponent(chemblId)}/top-ligands${query({ limit })}`);
export const fetchTargetReport = async (targetId, lang = "en") => request(`/report/target/${encodeURIComponent(targetId)}${query({ lang })}`);
export const fetchCompounds = async (params = {}) => request(`/compounds${query(params)}`);
export const compoundStructureUrl = (chemblId, width = 160, height = 120) => url(`/compounds/${encodeURIComponent(chemblId)}/structure.svg?w=${width}&h=${height}`);
export const fetchCompound = async (chemblId) => request(`/compounds/${encodeURIComponent(chemblId)}`);
export const fetchBioactivity = async (params = {}) => request(`/activities${query(params)}`);
export const predict = async (payload) => request("/predict", json(payload));
export const screen = async (payload) => request("/baseline/predict", json(payload));
export const admet = async (smiles) => request("/admet", json({ smiles }));
export const fetchBaselineStatus = async () => request("/baseline/status");
export const predictBaseline = async (payload) => request("/baseline/predict", json(payload));
export const fetchModelStatus = async () => request("/model/status");
export const fetchEvidence = async () => request("/evidence");
export const fetchEvidenceConfidence = async (compoundId, targetId) => request(`/evidence-confidence${query({ compound_id: compoundId, target_id: targetId })}`);
export const fetchQuality = async () => request("/quality");
export const fetchSimilar = async (chemblId, limit = 10) => request(`/similar/${encodeURIComponent(chemblId)}${query({ limit })}`);
export const compareEvidence = async (compound, protein) => request(`/compare${query({ compound, protein })}`);
export const fetchFeatures = async () => request("/features");
export const fetchHealth = async () => requestUrl(`${BASE.replace(/\/api\/?$/, "")}/health`);
export const fetchApiHealth = async () => request("/health");
export const fetchAccount = async () => request("/account/me", { credentials: "include" });
export const register = async (credentials) => request("/auth/register", { ...json(credentials), credentials: "include" });
export const login = async (credentials) => request("/auth/login", { ...json(credentials), credentials: "include" });
export const logout = async () => request("/auth/logout", { ...json({}), credentials: "include" });

// Compatibility surface for legacy pages that are no longer mounted by the new shell.
export const api = {
  baselineStatus: fetchBaselineStatus,
  baselinePredict: predictBaseline,
  account: async () => {
    try { return await fetchAccount(); } catch (error) {
      if (/unauthorized|401/i.test(error.message)) return null;
      throw error;
    }
  },
  register,
  login,
  logout,
  stats: fetchStats,
  features: fetchFeatures,
  evidence: fetchEvidence,
  evidenceConfidence: fetchEvidenceConfidence,
  quality: fetchQuality,
  similar: fetchSimilar,
  compare: compareEvidence,
  compounds: fetchCompounds,
  compound: fetchCompound,
  proteins: fetchTargets,
  protein: fetchTarget,
  topLigands: fetchTopLigands,
  targetReport: fetchTargetReport,
  activities: fetchBioactivity,
  predict,
  batchPredict: (payload) => request("/batch-predict", json(payload)),
  admet,
};
