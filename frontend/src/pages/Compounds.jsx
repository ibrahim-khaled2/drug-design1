/* Compound properties and activity counts from ChEMBL. */

import React, { useEffect, useRef, useState } from "react";
import { Missing, orMissing, Stats, StatArt } from "../components/ui.jsx";
import { IconSearch } from "../components/Icons.jsx";
import { compoundStructureUrl, fetchCompounds, fetchStats } from "../api.js";
import { downloadCsv } from "../lib/utils.js";

const formatCount = (value) => value !== null && value !== undefined && value !== "" && Number.isFinite(Number(value)) ? Number(value).toLocaleString("en-US") : "-";
const formatNumber = (value, digits = 1) => value !== null && value !== undefined && value !== "" && Number.isFinite(Number(value)) ? Number(value).toFixed(digits) : "-";
const PAGE_SIZE = 10;

function StructureCell({ item, onOpen }) {
  const [failed, setFailed] = useState(false);
  if (!item.smiles || failed) return <Missing />;
  const label = `2D structure of ${item.name || item.chembl_id}`;
  return (
    <button type="button" className="dd-structure-btn" onClick={() => onOpen(item)} title="Enlarge structure" aria-label={`Enlarge ${label}`}>
      <img className="dd-structure" src={compoundStructureUrl(item.chembl_id)} alt={label} width="120" height="90" loading="lazy" onError={() => setFailed(true)} />
    </button>
  );
}

function Compounds() {
  const [stats, setStats] = useState(null);
  const [compounds, setCompounds] = useState([]);
  const [total, setTotal] = useState(null);
  const [searchInput, setSearchInput] = useState("");
  const [query, setQuery] = useState("");
  const [offset, setOffset] = useState(0);
  const [loading, setLoading] = useState(true);
  const [error, setError] = useState("");
  const [statsError, setStatsError] = useState("");
  const [selectedCompound, setSelectedCompound] = useState(null);
  const detailDialog = useRef(null);
  useEffect(() => {
    const dialog = detailDialog.current;
    if (selectedCompound && dialog && !dialog.open) dialog.showModal();
  }, [selectedCompound]);
  const closeDetails = () => detailDialog.current?.close();
  useEffect(() => {
    let active = true;
    fetchStats().then((nextStats) => { if (active) setStats(nextStats); })
      .catch((err) => { if (active) setStatsError(err.message || "Unable to load compound statistics."); });
    return () => { active = false; };
  }, []);
  useEffect(() => {
    let active = true;
    setLoading(true);
    setError("");
    fetchCompounds({ limit: PAGE_SIZE, offset, q: query })
      .then((page) => {
        if (!active) return;
        setCompounds(page?.items || []);
        setTotal(page?.total ?? 0);
      })
      .catch((err) => { if (active) setError(err.message || "Unable to load compounds."); })
      .finally(() => { if (active) setLoading(false); });
    return () => { active = false; };
  }, [offset, query]);
  const pageNumber = Math.floor(offset / PAGE_SIZE) + 1;
  const pageCount = Math.ceil((total || 0) / PAGE_SIZE);
  const exportCompounds = () => downloadCsv("chembl-compounds.csv", [
    ["ChEMBL ID", "Name", "IUPAC name", "SMILES", "Molecular weight", "cLogP", "Max phase", "Lipinski violations", "Activity records"],
    ...compounds.map((item) => [
      item.chembl_id, item.name, item.iupac_name, item.smiles, item.molecular_weight, item.alogp,
      item.max_phase, item.ro5_violations, item.activity_count,
    ]),
  ]);
  return (
    <>
      <header className="dd-card dd-page-head">
        <h1 className="dd-h1">Compound set</h1>
        <p className="dd-sub">{formatCount(stats?.compounds)} compounds from the local ChEMBL 37 dataset. Properties below are the fields returned by the compound index.</p>
        {statsError && <p className="dd-error" role="alert">{statsError}</p>}
      </header>

      <Stats items={[
        { value: formatCount(stats?.compounds), label: "Unique compounds", icon: <StatArt name="capsule" /> },
        { value: formatCount(stats?.activities), label: "Measured activity records", icon: <StatArt name="bars" /> },
      ]} />

      <form className="dd-card dd-toolbar dd-search-form dd-mt16" onSubmit={(event) => { event.preventDefault(); setOffset(0); setQuery(searchInput.trim()); }}>
        <label className="dd-search">
          <IconSearch />
          <input value={searchInput} onChange={(event) => setSearchInput(event.target.value)} placeholder="Search compound name, ChEMBL ID or SMILES" />
        </label>
        <button type="submit" className="dd-btn dd-btn-ghost">Search</button>
      </form>

      <section className="dd-card dd-card-flush dd-mt16">
        <div className="dd-card-head" style={{ padding: "18px 20px 12px" }}>
          <span className="dd-card-title">Compounds</span>
          <button type="button" className="dd-link" onClick={exportCompounds} disabled={!compounds.length}>Export current page ({formatCount(compounds.length)}) CSV →</button>
        </div>
        {!loading && !error && compounds.length > 0 && (
          <p className="dd-table-note">
            Missing data on this page only: {formatCount(compounds.length - compounds.filter((item) => item.molecular_weight != null).length)} of {formatCount(compounds.length)} compounds
            have no molecular weight and {formatCount(compounds.length - compounds.filter((item) => item.alogp != null).length)} of {formatCount(compounds.length)} have no cLogP.
          </p>
        )}
        <div className="dd-table-scroll" tabIndex={0} role="region" aria-label="Compounds table">
        <table className="dd-table">
          <thead>
            <tr>
              <th>Structure</th><th>Compound</th><th className="is-num">MW</th><th className="is-num">cLogP</th>
              <th className="is-num">Max phase</th><th className="is-num">RO5 violations</th><th className="is-num">Activity records</th>
            </tr>
          </thead>
          <tbody>
            {loading ? <tr><td colSpan="7">Loading...</td></tr> : error ? <tr><td colSpan="7">{error}</td></tr> : compounds.length ? compounds.map((item) => (
              <tr key={item.chembl_id}>
                <td><StructureCell item={item} onOpen={setSelectedCompound} /></td>
                <td><span className="dd-cell-name"><span className="is-strong">{item.name || item.chembl_id}</span>{item.iupac_name && <span className="dd-iupac" title={item.iupac_name}>{item.iupac_name}</span>}{item.name && <em>{item.chembl_id}</em>}</span></td>
                <td className="is-num">{orMissing(formatNumber(item.molecular_weight))}</td>
                <td className="is-num">{orMissing(formatNumber(item.alogp))}</td>
                <td className="is-num">{item.max_phase ?? <Missing />}</td>
                <td className="is-num">{orMissing(formatCount(item.ro5_violations))}</td>
                <td className="is-num">{orMissing(formatCount(item.activity_count))}</td>
              </tr>
            )) : <tr><td colSpan="7">No compounds match this search.</td></tr>}
          </tbody>
        </table>
        </div>
        <div className="dd-table-foot">
          <span>{loading ? "Loading compounds..." : `Showing ${formatCount(offset + (compounds.length ? 1 : 0))}–${formatCount(offset + compounds.length)} of ${formatCount(total)} · ordered by activity record count`}</span>
          <span className="dd-page-actions">
            <button type="button" className="dd-btn dd-btn-ghost" onClick={() => setOffset(Math.max(0, offset - PAGE_SIZE))} disabled={offset === 0 || loading}>Previous</button>
            <span>Page {formatCount(pageNumber)} of {formatCount(pageCount)}</span>
            <button type="button" className="dd-btn dd-btn-ghost" onClick={() => setOffset(offset + PAGE_SIZE)} disabled={offset + PAGE_SIZE >= (total || 0) || loading}>Next</button>
          </span>
        </div>
      </section>

      <dialog
        ref={detailDialog}
        className="dd-target-dialog"
        aria-labelledby="dd-compound-dialog-title"
        onClose={() => setSelectedCompound(null)}
      >
        {selectedCompound && (
          <>
            <div className="dd-target-dialog-head">
              <div>
                <h2 id="dd-compound-dialog-title">{selectedCompound.name || selectedCompound.chembl_id}</h2>
                <p>{selectedCompound.iupac_name || "2D chemical structure"}</p>
              </div>
              <button type="button" className="dd-target-dialog-close" onClick={closeDetails} aria-label="Close compound details">×</button>
            </div>
            <div className="dd-target-detail">
              <img className="dd-structure-large" src={compoundStructureUrl(selectedCompound.chembl_id, 600, 450)} alt={`2D structure of ${selectedCompound.name || selectedCompound.chembl_id}`} />
              <dl className="dd-target-facts">
                <div><dt>ChEMBL</dt><dd>{selectedCompound.chembl_id || "-"}</dd></div>
                <div><dt>Molecular weight</dt><dd>{formatNumber(selectedCompound.molecular_weight)}</dd></div>
                <div><dt>cLogP</dt><dd>{formatNumber(selectedCompound.alogp)}</dd></div>
                <div><dt>Max phase</dt><dd>{selectedCompound.max_phase ?? "-"}</dd></div>
                <div><dt>Activity records</dt><dd>{formatCount(selectedCompound.activity_count)}</dd></div>
                <div><dt>SMILES</dt><dd className="dd-smiles">{selectedCompound.smiles || "-"}</dd></div>
              </dl>
            </div>
          </>
        )}
      </dialog>
    </>
  );
}

export default Compounds;
