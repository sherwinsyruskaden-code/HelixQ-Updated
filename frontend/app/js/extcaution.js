// Pure wording for the independent-check line shown beside predictions (no DOM, so it can be tested alone).
const f2 = (v) => (v == null || Number.isNaN(v) ? "n/a" : Number(v).toFixed(2));
const pc = (v) => (v == null ? "n/a" : Math.round(v * 100) + " %");
const nf = (v) => Number(v).toLocaleString("en-US");
const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]);

/** Display only: the stored status and thresholds are never changed here. */
export function extCautionText(rep) {
  if (!rep || !rep.metrics) return null;
  const m = rep.metrics, failed = rep.status === "failed_external" || rep.status === "inconclusive";
  const weak = [];
  if (m.r2 != null && m.r2 < 0) weak.push(`R² is negative (${f2(m.r2)}), so errors are larger than from always guessing the mean`);
  if (m.interval_coverage != null && m.interval_coverage < 0.8) weak.push(`the 90 % intervals covered only ${pc(m.interval_coverage)}`);
  const lead = failed ? "Exploratory only" : weak.length ? "Weak independent evidence" : "";
  const body = `On ${nf(rep.n)} compounds measured in other publications, Spearman ${f2(m.spearman)}, RMSE ${f2(m.rmse)} against ${f2(m.baseline_train_mean?.rmse)} for guessing the training mean, R² ${f2(m.r2)}, and the 90 % intervals covered ${pc(m.interval_coverage)}.`;
  const why = weak.length ? ` Caution: ${weak.join("; and ")}.` : "";
  const tail = failed ? " Treat predictions for this target as exploratory, not independently validated. Assay and mutant differences inside BindingDB records may contribute." : weak.length ? " Treat predictions for this target as exploratory." : "";
  return { bad: failed || weak.length > 0, html: `<b>${lead ? esc(lead) + ". " : ""}Independent check: ${esc(rep.label)}.</b> ${body}${why}${tail} <a href="#extval" data-extlink>Details</a>` };
}
