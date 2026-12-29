// First-in-human dose and one-compartment PK. Pure logic: no page access.
// Units: dose mg, weight kg, clearance L/h, volume L, concentration mg/L, time h.
export const KM_HUMAN = 37;   // FDA 2005 guidance, tables 1 and 3: Km, reference weight, working range
export const SPECIES = { mouse: ["Mouse", 3, 0.02, 0.011, 0.034], hamster: ["Hamster", 5, 0.08, 0.047, 0.157], rat: ["Rat", 6, 0.15, 0.08, 0.27], ferret: ["Ferret", 7, 0.3, 0.16, 0.54], guinea: ["Guinea pig", 8, 0.4, 0.208, 0.7], rabbit: ["Rabbit", 12, 1.8, 0.9, 3], dog: ["Dog", 20, 10, 5, 17], monkey: ["Monkey (cynomolgus, rhesus)", 12, 3, 1.4, 4.9], marmoset: ["Marmoset", 6, 0.35, 0.14, 0.72], squirrel: ["Squirrel monkey", 7, 0.6, 0.29, 0.97], baboon: ["Baboon", 20, 12, 7, 23], micropig: ["Micro-pig", 27, 20, 10, 33], minipig: ["Mini-pig", 35, 40, 25, 64] };
export function hed(key, noael, w, human, basis = "area") {   // human equivalent dose, mg/kg
  if (basis === "weight") return { v: noael, how: "weight" }; const [, km, , lo, hi] = SPECIES[key]; if (w >= lo && w <= hi) return { v: noael * km / KM_HUMAN, how: "km" }; return { v: noael * (w / human) ** 0.33, how: "formula" };
}
const ok = (x) => Number.isFinite(x) && x > 0;
export function safeStart(d) {   // d.animals [{key,w,noael}], d.weight, d.factor, d.basis, d.pick ("low" or a species key)
  const rows = d.animals.filter((a) => ok(a.noael) && ok(a.w)).map((a) => ({ ...a, ...hed(a.key, a.noael, a.w, d.weight, d.basis) })); if (!rows.length) return null;
  const low = rows.reduce((a, b) => b.v < a.v ? b : a), use = rows.find((r) => r.key === d.pick) || low; return { rows, use, low, perKg: use.v / d.factor, dose: use.v / d.factor * d.weight, limit: use.v * d.weight };
}

// ---------- scaling animal PK to people: Y = a x W^b ----------
export const toLh = (mlMinKg, w) => mlMinKg * 0.06 * w;
export function fit(pts) {   // least squares on logs; pts [[weight, value]]
  const p = pts.filter(([w, y]) => ok(w) && ok(y)); if (p.length < 2 || new Set(p.map((x) => x[0])).size < 2) return null; const X = p.map((x) => Math.log(x[0])), Y = p.map((x) => Math.log(x[1])), n = p.length, mx = X.reduce((a, b) => a + b) / n, my = Y.reduce((a, b) => a + b) / n, sxx = X.reduce((s, x) => s + (x - mx) ** 2, 0), b = X.reduce((s, x, i) => s + (x - mx) * (Y[i] - my), 0) / sxx, a = Math.exp(my - b * mx), rss = X.reduce((s, x, i) => s + (Y[i] - my - b * (x - mx)) ** 2, 0), tss = Y.reduce((s, y) => s + (y - my) ** 2, 0);
  return { a, b, n, r2: tss > 0 ? 1 - rss / tss : 1, at: (w) => a * w ** b, pts: p };
}
export function scale(d) {
  const cl = fit(d.animals.filter((a) => ok(a.cl)).map((a) => [a.w, toLh(a.cl, a.w)])), v = fit(d.animals.filter((a) => ok(a.v)).map((a) => [a.w, a.v * a.w])), one = d.animals.filter((a) => ok(a.cl) && ok(a.w)).map((a) => ({ key: a.key, cl: toLh(a.cl, a.w) * (d.weight / a.w) ** 0.75 }));
  return { cl, v, one, clHuman: ok(d.clUser) ? d.clUser : cl?.at(d.weight), vHuman: ok(d.vUser) ? d.vUser : v?.at(d.weight) };
}
export function exponentNote(b) { return b < 0.55 ? "low" : b <= 0.7 ? "good" : b <= 1 ? "high" : "steep"; }   // rule of exponents, Mahmood and Balian 1996

// ---------- drug level after one dose of 1 mg, then add doses up ----------
export function unit(k, t) {   // k: { cl, v, route: oral|bolus|infusion, ka, f, hours }
  if (t < 0) return 0; const e = k.cl / k.v; if (k.route === "bolus") return Math.exp(-e * t) / k.v; if (k.route === "infusion") { const T = k.hours, r = 1 / T / k.cl; return t <= T ? r * -Math.expm1(-e * t) : r * -Math.expm1(-e * T) * Math.exp(-e * (t - T)); }
  const q = k.f * k.ka / k.v; return Math.abs(k.ka - e) < 1e-6 * k.ka ? q * t * Math.exp(-e * t) : q / (k.ka - e) * (Math.exp(-e * t) - Math.exp(-k.ka * t));
}
export function peakTime(k) { const e = k.cl / k.v; return k.route === "bolus" ? 0 : k.route === "infusion" ? k.hours : Math.abs(k.ka - e) < 1e-6 * k.ka ? 1 / e : Math.log(k.ka / e) / (k.ka - e); }
export const level = (k, dose, tau, n, t) => { let s = 0; for (let i = 0; i < n && i * tau <= t; i++) s += unit(k, t - i * tau); return s * dose; };
const avail = (k) => k.route === "oral" ? k.f : 1;
export function facts(k, dose, tau) {   // single-dose and steady-state figures
  const e = k.cl / k.v, tp = peakTime(k), half = Math.LN2 / e, g = (r, t) => Math.exp(-r * t) / -Math.expm1(-r * tau); let ss, peak, slow = Math.min(e, k.route === "oral" ? k.ka : Infinity);
  if (k.route === "bolus") { ss = (t) => dose / k.v * g(e, t); peak = 0; } else if (k.route === "infusion") { const T = Math.min(k.hours, tau), r = dose / k.hours / k.cl; ss = (t) => t <= T ? r * (1 - Math.exp(-e * t) + -Math.expm1(-e * T) * Math.exp(-e * (tau + t - T)) / -Math.expm1(-e * tau)) : r * -Math.expm1(-e * T) * Math.exp(-e * (t - T)) / -Math.expm1(-e * tau); peak = T; }
  else if (Math.abs(k.ka - e) < 1e-6 * k.ka) { const kk = { ...k, ka: k.ka * 1.0001 }; return facts(kk, dose, tau); } else { const c = dose * k.f * k.ka / k.v / (k.ka - e); ss = (t) => c * (g(e, t) - g(k.ka, t)); peak = Math.log(k.ka * -Math.expm1(-e * tau) / (e * -Math.expm1(-k.ka * tau))) / (k.ka - e); }
  return { half, slowHalf: Math.LN2 / slow, tmax: tp, cmax: dose * unit(k, tp), auc: dose * avail(k) / k.cl, ssMax: ss(peak), ssMin: ss(tau), ssPeak: peak, gain: ss(peak) / (dose * unit(k, tp)), steady: Math.log(10) / slow, ss };
}

// ---------- effect and MABEL ----------
export const nM = (mgL, mw) => mgL / mw * 1e6, mgL = (n, mw) => n * mw / 1e6;
export const effect = (freeNM, ec50, hill = 1) => freeNM <= 0 ? 0 : 1 / (1 + (ec50 / freeNM) ** hill);
export function mabel(d, k) {   // dose whose single-dose peak gives the chosen effect
  const free = d.ec50 * (d.target / (1 - d.target)) ** (1 / d.hill), total = mgL(free / d.fu, d.mw); return { free, total, dose: total / unit(k, peakTime(k)) };
}

// ---------- dose steps ----------
export const PLANS = { double: ["Double each time", () => 2], fib: ["Smaller and smaller steps", (i) => [2, 1.67, 1.5, 1.4][i] ?? 1.33], half: ["Three times each step", () => 3], careful: ["Half as much again", () => 1.5] };
export const tidyDown = (x) => { if (!ok(x)) return x; const p = 10 ** (Math.floor(Math.log10(x) + 1e-12) - 1); return Number((Math.floor(x / p + 1e-9) * p).toPrecision(2)); };
// Exposure at the dose without harm: the lowest across species, or the chosen species if one was picked.
export function animalAUC(d, s) {
  const all = s.rows.map((a) => ok(a.auc) ? { key: a.key, v: a.auc, how: "measured" } : ok(a.cl) ? { key: a.key, v: a.noael / (a.cl * 0.06), how: "estimated" } : null).filter(Boolean), pick = all.filter((a) => a.key === d.pick), use = pick.length ? pick : all; return use.length ? use.reduce((a, b) => b.v < a.v ? b : a) : null;
}
export function ladder(d, k, start, cap, max = 12) {   // stops at the first step over the animal limit
  const out = []; let x = start; for (let i = 0; i < max; i++) { const f = facts(k, x, d.tau), rep = d.n > 1, peak = rep ? f.ssMax : f.cmax, auc = rep ? f.auc * 24 / d.tau : f.auc, r = { dose: x, up: i ? x / out[i - 1].dose : null, peak, auc, effect: effect(nM(peak, d.mw) * d.fu, d.ec50, d.hill), margin: cap ? cap / auc : null }; out.push(r); if (cap && r.margin < 1) break; x = tidyNear(x * PLANS[d.plan][1](i)); } return out;
}
const tidyNear = (x) => Number(x.toPrecision(2));

// ---------- checking the inputs ----------
export function problems(d) {
  const e = [], need = (k, lo, hi, m) => { if (!(Number.isFinite(d[k]) && d[k] >= lo && d[k] <= hi)) e.push([k, m]); };
  need("weight", 30, 200, "Enter a human weight from 30 to 200 kg."); need("factor", 1, 1000, "Enter a safety factor of 1 or more."); need("mw", 50, 1e6, "Enter a molecular weight from 50 to 1,000,000 g/mol."); need("ec50", 1e-6, 1e9, "Enter a potency above 0 nM."); need("hill", 0.2, 10, "Enter a steepness from 0.2 to 10."); need("target", 0.001, 0.99, "Enter an effect from 0.1 to 99%."); need("fu", 1e-5, 1, "Enter an unbound share from 0.001 to 100%."); need("tau", 1, 2000, "Enter 1 hour or more between doses."); need("n", 1, 60, "Enter 1 to 60 doses.");
  if (d.route === "oral") { need("ka", 0.01, 50, "Enter an absorption rate from 0.01 to 50 per hour."); need("f", 0.001, 1, "Enter an absorbed share from 0.1 to 100%."); } if (d.route === "infusion") { need("hours", 0.01, 72, "Enter an infusion time up to 72 hours."); if (!e.length && d.n > 1 && d.hours > d.tau) e.push(["hours", "The infusion can't last longer than the time between doses."]); }
  d.animals.forEach((a, i) => { if (!ok(a.w)) e.push([`w${i}`, "Enter each animal's weight."]); for (const k of ["noael", "cl", "v", "auc"]) if (a[k] !== null && !ok(a[k])) e.push([`${k}${i}`, "Animal results must be numbers above 0, or left empty."]); }); if (e.length) return e;
  if (!d.animals.some((a) => ok(a.noael))) e.push(["noael0", "Enter a highest safe dose for at least one species."]); const s = scale(d); if (!ok(s.clHuman)) e.push(["clUser", "Enter clearance for two species of different weights, or type a human clearance."]); if (!ok(s.vHuman)) e.push(["vUser", "Enter volume for two species of different weights, or type a human volume."]); return e;
}
