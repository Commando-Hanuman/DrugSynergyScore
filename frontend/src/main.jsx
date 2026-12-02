import React, { useEffect, useState } from 'react';
import { createRoot } from 'react-dom/client';
import {
  Activity,
  Atom,
  Beaker,
  BrainCircuit,
  ChevronDown,
  Database,
  FlaskConical,
  HeartPulse,
  Info,
  Loader2,
  ShieldAlert,
} from 'lucide-react';
import './style.css';

const API = '';

function App() {
  const [drugs, setDrugs] = useState([]);
  const [cells, setCells] = useState([]);
  const [health, setHealth] = useState(null);
  const [a, setA] = useState('');
  const [b, setB] = useState('');
  const [cell, setCell] = useState('');
  const [result, setResult] = useState(null);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState('');

  useEffect(() => {
    Promise.all([
      fetch(API + '/api/drugs').then((r) => r.json()),
      fetch(API + '/api/cell-lines').then((r) => r.json()),
      fetch(API + '/api/health').then((r) => r.json()),
    ])
      .then(([d, c, h]) => {
        const drugList = d.drugs || [];
        const cellList = c.cell_lines || [];
        setDrugs(drugList);
        setCells(cellList);
        setHealth(h);
        setA(drugList[0] || '');
        setB(drugList[1] || drugList[0] || '');
        setCell(cellList[0] || '');
      })
      .catch(() => setError('Cannot reach API. Start FastAPI on port 8000.'));
  }, []);

  const canPredict = Boolean(a && b && cell && a !== b);

  async function predict(e) {
    e.preventDefault();
    if (!canPredict) return;
    setError('');
    setResult(null);
    setBusy(true);
    try {
      const r = await fetch(API + '/api/predict', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ drug1: a, drug2: b, cell_line: cell }),
      });
      const j = await r.json();
      if (!r.ok) throw new Error(j.detail || 'Prediction failed');
      setResult(j);
    } catch (err) {
      setError(err.message);
    } finally {
      setBusy(false);
    }
  }

  const risk = result?.safety?.risk_probability;

  return (
    <div className="app">
      <header className="topbar">
        <div className="brand">
          <span className="brand-badge">
            <FlaskConical size={18} />
          </span>
          <div>
            <strong>Synergizer</strong>
            <small>Synergy Score Analyzer</small>
          </div>
        </div>
        <div className="status-pill">
          <span className="dot" />
          API Ready
        </div>
      </header>

      <main className="container">
        <section className="intro">
          <p className="tag">Trimodal Combination Screening</p>
          <h1>
            Drug synergy &amp; safety, <span>clearly structured.</span>
          </h1>
          <p className="lead">
            Select two compounds and a target cell line to estimate synergy scores, inspect
            adverse-effect overlap, and check model readiness.
          </p>
        </section>

        <div className="top-grid">
          <section className="card input-card">
            <div className="card-head">
              <div>
                <span className="step">01 · PAIR BUILDER</span>
                <h2>Select Compounds &amp; Cell Line</h2>
              </div>
              {a === b && a && <span className="warn-chip">Choose two distinct drugs</span>}
            </div>

            <form onSubmit={predict} className="pair-form">
              <div className="drug-row">
                <div className="drug-box">
                  <label htmlFor="drug-a">DRUG A</label>
                  <div className="select-box">
                    <Beaker size={16} className="lead-icon" />
                    <select id="drug-a" value={a} onChange={(e) => setA(e.target.value)}>
                      {drugs.map((d) => (
                        <option key={d} value={d}>
                          {d}
                        </option>
                      ))}
                    </select>
                    <ChevronDown size={15} className="trail-icon" />
                  </div>
                </div>

                <div className="plus-divider" aria-hidden="true">
                  +
                </div>

                <div className="drug-box">
                  <label htmlFor="drug-b">DRUG B</label>
                  <div className="select-box">
                    <Beaker size={16} className="lead-icon" />
                    <select id="drug-b" value={b} onChange={(e) => setB(e.target.value)}>
                      {drugs.map((d) => (
                        <option key={d} value={d}>
                          {d}
                        </option>
                      ))}
                    </select>
                    <ChevronDown size={15} className="trail-icon" />
                  </div>
                </div>
              </div>

              <div className="action-row">
                <div className="cell-box">
                  <label htmlFor="cell-line">CANCER CELL LINE</label>
                  <div className="select-box">
                    <Database size={16} className="lead-icon" />
                    <select id="cell-line" value={cell} onChange={(e) => setCell(e.target.value)}>
                      {cells.map((c) => (
                        <option key={c} value={c}>
                          {c}
                        </option>
                      ))}
                    </select>
                    <ChevronDown size={15} className="trail-icon" />
                  </div>
                </div>

                <button type="submit" className="run-btn" disabled={!canPredict || busy}>
                  {busy ? <Loader2 size={17} className="spin" /> : <BrainCircuit size={17} />}
                  <span>{busy ? 'Running…' : 'Predict Synergy'}</span>
                </button>
              </div>
            </form>

            {error && (
              <div className="alert alert-error" role="alert">
                <Info size={16} />
                <span>{error}</span>
              </div>
            )}

            <div className="chips-row">
              <span>
                <Atom size={14} /> Chemical fingerprints
              </span>
              <span>
                <Activity size={14} /> Gene expression
              </span>
              <span>
                <Database size={14} /> Cell-line context
              </span>
            </div>
          </section>

          <aside className="card readiness-card">
            <div className="card-head">
              <div>
                <span className="step">MODEL STATUS</span>
                <h2>Pipeline Readiness</h2>
              </div>
            </div>
            <p className="card-note">
              Baseline synergy uses your DrugComb dataset. Trimodal fusion and pair safety
              activate once their source datasets are trained.
            </p>
            <ul className="status-list">
              {[
                ['Synergy baseline', health?.synergy_baseline_ready],
                ['Trimodal fusion', health?.trimodal_ready],
                ['Safety classifier', health?.safety_model_ready],
              ].map(([label, ready]) => (
                <li key={label}>
                  <span>{label}</span>
                  <strong className={ready ? 'is-ready' : 'is-pending'}>
                    {ready ? 'READY' : 'PENDING'}
                  </strong>
                </li>
              ))}
            </ul>
          </aside>
        </div>

        {result && (
          <section className="card results-card">
            <div className="card-head">
              <div>
                <span className="step">02 · PREDICTION OUTPUT</span>
                <h2>Combination Report</h2>
              </div>
              <span className="model-tag">{result.synergy_model}</span>
            </div>

            <div className="metrics-grid">
              <article className="metric highlight">
                <span className="metric-title">PREDICTED SYNERGY SCORE</span>
                <div className="metric-num">{Number(result.synergy_score).toFixed(3)}</div>
                <p>Continuous regression output on training dataset scale.</p>
                <div className="metric-caption">
                  <Activity size={14} /> Research estimate, not clinical response
                </div>
              </article>

              <article className="metric">
                <span className="metric-title">SAFETY RISK ESTIMATE</span>
                <div className="metric-num alt">
                  {risk == null ? 'Not trained' : `${(risk * 100).toFixed(1)}%`}
                </div>
                <p>{result.safety.message}</p>
                <div className="metric-caption">
                  <ShieldAlert size={14} />
                  {risk == null ? 'No risk probability available' : 'Model-estimated safety risk'}
                </div>
              </article>
            </div>

            <div className="effects-box">
              <div className="effects-head">
                <HeartPulse size={16} />
                <span>Adverse-Effect Profile Comparison</span>
              </div>

              <div className="effects-cols">
                <div>
                  <h3>{result.drug1}</h3>
                  {result.side_effects.drug1.length ? (
                    <div className="pill-wrap">
                      {result.side_effects.drug1.map((x) => (
                        <span className="effect-pill" key={x}>
                          {x}
                        </span>
                      ))}
                    </div>
                  ) : (
                    <p className="empty-txt">No profile loaded</p>
                  )}
                </div>

                <div>
                  <h3>{result.drug2}</h3>
                  {result.side_effects.drug2.length ? (
                    <div className="pill-wrap">
                      {result.side_effects.drug2.map((x) => (
                        <span className="effect-pill" key={x}>
                          {x}
                        </span>
                      ))}
                    </div>
                  ) : (
                    <p className="empty-txt">No profile loaded</p>
                  )}
                </div>
              </div>

              <div className="overlap-box">
                <strong>Shared Adverse Effects</strong>
                {result.side_effects.overlap.length ? (
                  <div className="pill-wrap">
                    {result.side_effects.overlap.map((x) => (
                      <span className="effect-pill shared" key={x}>
                        {x}
                      </span>
                    ))}
                  </div>
                ) : (
                  <p className="empty-txt">No overlapping effects in loaded profiles</p>
                )}
              </div>
            </div>

            {result.notice && (
              <div className="alert alert-note">
                <Info size={16} />
                <span>{result.notice}</span>
              </div>
            )}
          </section>
        )}

        <footer className="footer">
          <span>SYNERGIX · RESEARCH PROTOTYPE</span>
          <span>For research use only — not for clinical decisions</span>
        </footer>
      </main>
    </div>
  );
}

createRoot(document.getElementById('root')).render(<App />);