/* BIO-jinx extended labs v1.1.0 — runs entirely in the browser; nothing is uploaded.
   Adds: Pipeline, CRISPR guides, Plasmid map, Primer dimer/hairpin, MSA + tree,
   Codon optimizer, Hydropathy, and 3D structure analysis (Ramachandran, SASA,
   interactions, neighbourhood, superposition/RMSD). */
(function () {
"use strict";
const VERSION = "1.1.0";

/* ---------- core helpers ---------- */
const T = (() => { const B = "TCAG", A = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", t = {}; let k = 0;
  for (const a of B) for (const b of B) for (const c of B) t[a + b + c] = A[k++]; return t; })();
const COMP = { A: "T", T: "A", C: "G", G: "C" };
const rc = s => [...s].reverse().map(x => COMP[x] || "N").join("");
const cleanDNA = t => String(t).replace(/^>.*$/gm, "").replace(/[^A-Za-z]/g, "").toUpperCase().replace(/U/g, "T");
const translate = s => { let p = ""; for (let i = 0; i + 2 < s.length; i += 3) p += T[s.slice(i, i + 3)] || "X"; return p; };
const gcPct = s => s.length ? 100 * (s.match(/[GC]/g) || []).length / s.length : 0;
const esc = s => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const mulberry32 = a => () => { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
function parseFasta(text) {
  const recs = []; let cur = null;
  for (const line of String(text).split(/\r?\n/)) {
    if (line.startsWith(">")) { cur = { id: line.slice(1).trim() || "seq" + (recs.length + 1), seq: "" }; recs.push(cur); }
    else if (line.trim()) { if (!cur) { cur = { id: "seq1", seq: "" }; recs.push(cur); } cur.seq += line.replace(/[^A-Za-z*-]/g, "").toUpperCase(); }
  }
  return recs;
}
function findOrfs(dna, minAa) {
  const out = [], L = dna.length;
  for (const [strand, s] of [["+", dna], ["-", rc(dna)]]) for (let f = 0; f < 3; f++) {
    let st = -1;
    for (let i = f; i + 2 < s.length; i += 3) {
      const c = s.slice(i, i + 3);
      if (st < 0 && c === "ATG") st = i;
      else if (st >= 0 && T[c] === "*") {
        const aa = (i - st) / 3;
        if (aa >= minAa) out.push({ strand, frame: f + 1, start: strand === "+" ? st + 1 : L - i - 2, end: strand === "+" ? i + 3 : L - st, aa, seq: s.slice(st, i) });
        st = -1;
      }
    }
  }
  return out.sort((a, b) => b.aa - a.aa);
}
const ENZ = [["EcoRI","GAATTC",1],["BamHI","GGATCC",1],["HindIII","AAGCTT",1],["NotI","GCGGCCGC",2],["XhoI","CTCGAG",1],["XbaI","TCTAGA",1],["SalI","GTCGAC",1],["KpnI","GGTACC",5],["SacI","GAGCTC",5],["NcoI","CCATGG",1],["NdeI","CATATG",2],["PstI","CTGCAG",5],["SmaI","CCCGGG",3],["EcoRV","GATATC",3],["BglII","AGATCT",1],["SpeI","ACTAGT",1],["NheI","GCTAGC",1],["ApaI","GGGCCC",5],["ClaI","ATCGAT",2],["MluI","ACGCGT",1],["AgeI","ACCGGT",1],["SphI","GCATGC",5],["NsiI","ATGCAT",5],["AscI","GGCGCGCC",2],["PacI","TTAATTAA",5]];
function enzymeSites(seq, circular) {
  const L = seq.length, res = [];
  for (const [name, site, off] of ENZ) {
    const hay = circular ? seq + seq.slice(0, site.length - 1) : seq, cuts = [];
    for (let i = hay.indexOf(site); i >= 0 && i < L; i = hay.indexOf(site, i + 1)) cuts.push((i + off) % L || L);
    res.push({ name, site, n: cuts.length, cuts });
  }
  return res;
}

/* ---------- primers: Tm and nearest-neighbour duplex energies ---------- */
const NN = { AA: [-7.9, -22.2], AT: [-7.2, -20.4], TA: [-7.2, -21.3], CA: [-8.5, -22.7], GT: [-8.4, -22.4], CT: [-7.8, -21.0], GA: [-8.2, -22.2], CG: [-10.6, -27.2], GC: [-9.8, -24.4], GG: [-8.0, -19.9] };
function tmNN(seq, na = 0.05, conc = 250e-9) {
  let H = 0, S = 0;
  for (let i = 0; i < seq.length - 1; i++) { const d = seq.slice(i, i + 2), k = NN[d] ? d : rc(d); H += NN[k][0]; S += NN[k][1]; }
  for (const e of [seq[0], seq[seq.length - 1]]) { if (e === "G" || e === "C") { H += 0.1; S -= 2.8; } else { H += 2.3; S += 4.1; } }
  S += 0.368 * (seq.length - 1) * Math.log(na);
  return Math.round((H * 1000 / (S + 1.987 * Math.log(conc / 4)) - 273.15) * 10) / 10;
}
const DG = { AA: -1.00, AT: -0.88, TA: -0.58, CA: -1.45, GT: -1.44, CT: -1.28, GA: -1.30, CG: -2.17, GC: -2.24, GG: -1.84 };
const dg = d => DG[d] !== undefined ? DG[d] : DG[rc(d)];
function runDG(s) { let g = 0; for (let i = 0; i < s.length - 1; i++) g += dg(s.slice(i, i + 2)); for (const e of [s[0], s[s.length - 1]]) g += (e === "G" || e === "C") ? 0.98 : 1.03; return g; }
/* ungapped best duplex between two 5'->3' oligos (runs >= 3 bp); flags 3'-end involvement */
function bestDuplex(a, b) {
  const rb = rc(b); let best = null;
  for (let d = -(rb.length - 1); d < a.length; d++) {
    let run = 0; const lo = Math.max(0, d), hi = Math.min(a.length, rb.length + d);
    for (let i = lo; i <= hi; i++) {
      if (i < hi && a[i] === rb[i - d]) { run++; continue; }
      if (run >= 3) {
        const start = i - run, g = runDG(a.slice(start, i));
        if (!best || g < best.dG) best = { dG: +g.toFixed(2), len: run, seg: a.slice(start, i), start: start + 1, threePrime: i === a.length || start - d === 0 };
      }
      run = 0;
    }
  }
  return best;
}
function bestHairpin(s) {
  let best = null;
  for (let L = 3; L <= 12; L++) for (let i = 0; i + 2 * L + 3 <= s.length; i++) for (let j = i + L + 3; j + L <= s.length; j++) {
    const st = s.slice(i, i + L);
    if (st === rc(s.slice(j, j + L))) { const g = runDG(st) + 3.5; if (!best || g < best.dG) best = { dG: +g.toFixed(2), stem: st, len: L, loop: j - i - L, threePrime: j + L === s.length }; }
  }
  return best;
}

/* ---------- alignment, MSA, tree ---------- */
function nw(a, b, m = 2, mm = -1, g = -2) {
  const R = a.length + 1, C = b.length + 1, S = new Float32Array(R * C), P = new Uint8Array(R * C);
  for (let i = 1; i < R; i++) { S[i * C] = i * g; P[i * C] = 2; }
  for (let j = 1; j < C; j++) { S[j] = j * g; P[j] = 3; }
  for (let i = 1; i < R; i++) for (let j = 1; j < C; j++) {
    const d = S[(i - 1) * C + j - 1] + (a[i - 1] === b[j - 1] ? m : mm), u = S[(i - 1) * C + j] + g, l = S[i * C + j - 1] + g;
    let v = d, p = 1; if (u > v) { v = u; p = 2; } if (l > v) { v = l; p = 3; }
    S[i * C + j] = v; P[i * C + j] = p;
  }
  let i = a.length, j = b.length, x = "", y = "";
  while (i > 0 || j > 0) { const p = P[i * C + j]; if (p === 1) { x = a[--i] + x; y = b[--j] + y; } else if (p === 2) { x = a[--i] + x; y = "-" + y; } else { x = "-" + x; y = b[--j] + y; } }
  return { a: x, b: y, score: S[R * C - 1] };
}
function kmerSim(a, b, k = 3) { const A = new Set(); for (let i = 0; i + k <= a.length; i++) A.add(a.slice(i, i + k)); let n = 0; for (let i = 0; i + k <= b.length; i++) if (A.has(b.slice(i, i + k))) n++; return n; }
function centerStarMSA(recs) {
  const n = recs.length; if (n < 2) throw new Error("Provide at least 2 sequences.");
  if (n > 25) throw new Error("Limit is 25 sequences."); if (recs.some(r => r.seq.length > 1000)) throw new Error("Each sequence must be 1,000 residues or fewer.");
  let c = 0, bs = -1;
  for (let i = 0; i < n; i++) { let s = 0; for (let j = 0; j < n; j++) if (i !== j) s += kmerSim(recs[i].seq, recs[j].seq); if (s > bs) { bs = s; c = i; } }
  const center = recs[c].seq, L = center.length, info = new Array(n);
  for (let i = 0; i < n; i++) {
    if (i === c) continue;
    const al = nw(center, recs[i].seq), ins = Array.from({ length: L + 1 }, () => ""), res = new Array(L).fill("-"); let k = 0;
    for (let col = 0; col < al.a.length; col++) { if (al.a[col] === "-") ins[k] += al.b[col]; else { res[k] = al.b[col]; k++; } }
    info[i] = { ins, res };
  }
  const maxIns = new Array(L + 1).fill(0);
  info.forEach(x => x && x.ins.forEach((s, k) => { if (s.length > maxIns[k]) maxIns[k] = s.length; }));
  return recs.map((r, i) => {
    let out = "";
    for (let k = 0; k <= L; k++) {
      out += (i === c ? "" : info[i].ins[k]).padEnd(maxIns[k], "-");
      if (k < L) out += i === c ? center[k] : info[i].res[k];
    }
    return { id: r.id, seq: out };
  });
}
function pDistance(aln) {
  const n = aln.length, D = Array.from({ length: n }, () => new Array(n).fill(0));
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
    let cmp = 0, diff = 0; for (let k = 0; k < aln[i].seq.length; k++) { const x = aln[i].seq[k], y = aln[j].seq[k]; if (x === "-" || y === "-") continue; cmp++; if (x !== y) diff++; }
    D[i][j] = D[j][i] = cmp ? diff / cmp : 1;
  }
  return D;
}
function nj(names, D) {
  const nodes = names.map(name => ({ name })); let d = D.map(r => r.slice()), act = nodes.map((_, i) => i);
  if (names.length === 1) return nodes[0];
  while (act.length > 2) {
    const n = act.length, r = act.map(i => act.reduce((s, j) => s + d[i][j], 0)); let best = 1e18, bi = 0, bj = 1;
    for (let x = 0; x < n; x++) for (let y = x + 1; y < n; y++) { const q = (n - 2) * d[act[x]][act[y]] - r[x] - r[y]; if (q < best) { best = q; bi = x; bj = y; } }
    const i = act[bi], j = act[bj]; let li = 0.5 * d[i][j] + (r[bi] - r[bj]) / (2 * (n - 2)), lj = d[i][j] - li; li = Math.max(li, 0); lj = Math.max(lj, 0);
    const k = nodes.length; nodes.push({ kids: [[nodes[i], li], [nodes[j], lj]] });
    d.forEach(rw => rw.push(0)); d.push(new Array(k + 1).fill(0));
    for (const m of act) if (m !== i && m !== j) d[k][m] = d[m][k] = Math.max(0.5 * (d[i][m] + d[j][m] - d[i][j]), 0);
    act = act.filter(m => m !== i && m !== j); act.push(k);
  }
  const [a, b] = act, len = d[a][b]; return { kids: [[nodes[a], len / 2], [nodes[b], len / 2]] };
}
const newick = t => (t.name !== undefined ? t.name.replace(/[\s(),:;]/g, "_") : "(" + t.kids.map(([c, l]) => newick(c) + ":" + l.toFixed(4)).join(",") + ")");
function treeSVG(tree) {
  let leaf = 0, maxX = 0; const lines = [], labels = [];
  (function lay(n, x) {
    if (n.name !== undefined) { n.x = x; n.y = leaf++; maxX = Math.max(maxX, x); return; }
    n.kids.forEach(([c, l]) => lay(c, x + l)); n.x = x; n.y = n.kids.reduce((s, [c]) => s + c.y, 0) / n.kids.length;
  })(tree, 0);
  const W = 420, sx = maxX > 0 ? W / maxX : 1, sy = 22, X = x => 10 + x * sx, Y = y => 14 + y * sy;
  (function draw(n) {
    if (n.name !== undefined) { labels.push(`<text x="${X(n.x) + 5}" y="${Y(n.y) + 3}" fill="#d5deea" font-size="10" font-family="monospace">${esc(n.name)}</text>`); return; }
    lines.push(`<line x1="${X(n.x)}" y1="${Y(n.kids[0][0].y)}" x2="${X(n.x)}" y2="${Y(n.kids[n.kids.length - 1][0].y)}" stroke="#8b97a8"/>`);
    n.kids.forEach(([c]) => { lines.push(`<line x1="${X(n.x)}" y1="${Y(c.y)}" x2="${X(c.x)}" y2="${Y(c.y)}" stroke="#8b97a8"/>`); draw(c); });
  })(tree);
  return `<svg viewBox="0 0 600 ${Y(leaf) + 4}" width="100%" style="max-width:640px">${lines.join("")}${labels.join("")}</svg>`;
}

/* ---------- codon optimizer ---------- */
const PREF = {
  ecoli: "A:GCG,GCC,GCA,GCT;R:CGT,CGC,CGG,CGA,AGA,AGG;N:AAC,AAT;D:GAT,GAC;C:TGC,TGT;Q:CAG,CAA;E:GAA,GAG;G:GGC,GGT,GGG,GGA;H:CAT,CAC;I:ATT,ATC,ATA;L:CTG,TTA,TTG,CTT,CTC,CTA;K:AAA,AAG;M:ATG;F:TTT,TTC;P:CCG,CCA,CCT,CCC;S:AGC,TCT,TCC,TCG,AGT,TCA;T:ACC,ACG,ACT,ACA;W:TGG;Y:TAT,TAC;V:GTG,GTT,GTC,GTA;*:TAA,TGA,TAG",
  human: "A:GCC,GCT,GCA,GCG;R:CGG,AGA,AGG,CGC,CGA,CGT;N:AAC,AAT;D:GAC,GAT;C:TGC,TGT;Q:CAG,CAA;E:GAG,GAA;G:GGC,GGA,GGG,GGT;H:CAC,CAT;I:ATC,ATT,ATA;L:CTG,CTC,TTG,CTT,TTA,CTA;K:AAG,AAA;M:ATG;F:TTC,TTT;P:CCC,CCT,CCA,CCG;S:AGC,TCC,TCT,AGT,TCA,TCG;T:ACC,ACA,ACT,ACG;W:TGG;Y:TAC,TAT;V:GTG,GTC,GTT,GTA;*:TGA,TAA,TAG",
  yeast: "A:GCT,GCC,GCA,GCG;R:AGA,AGG,CGT,CGA,CGC,CGG;N:AAT,AAC;D:GAT,GAC;C:TGT,TGC;Q:CAA,CAG;E:GAA,GAG;G:GGT,GGA,GGC,GGG;H:CAT,CAC;I:ATT,ATC,ATA;L:TTG,TTA,CTA,CTT,CTG,CTC;K:AAA,AAG;M:ATG;F:TTT,TTC;P:CCA,CCT,CCC,CCG;S:TCT,TCC,AGT,TCA,AGC,TCG;T:ACT,ACC,ACA,ACG;W:TGG;Y:TAT,TAC;V:GTT,GTC,GTA,GTG;*:TAA,TGA,TAG"
};
const PREFS = Object.fromEntries(Object.entries(PREF).map(([h, s]) => [h, Object.fromEntries(s.split(";").map(x => { const [a, c] = x.split(":"); return [a, c.split(",")]; }))]));
function optimizeCodons(protein, host, avoid, mode, seed) {
  const tbl = PREFS[host], rnd = mulberry32(seed >>> 0), prot = protein.replace(/\*+$/, "") + "*";
  const idx = [...prot].map(a => { if (!tbl[a]) throw new Error("Unsupported residue: " + a); return mode === "sampled" && tbl[a].length > 1 && rnd() < 0.35 ? 1 : 0; });
  const codons = () => [...prot].map((a, i) => tbl[a][idx[i]]);
  const bad = avoid.map(s => s.toUpperCase()).filter(s => /^[ACGT]{4,}$/.test(s));
  const hits = () => { const dna = codons().join(""); return bad.reduce((n, s) => n + (dna.split(s).length - 1) + (dna.split(rc(s)).length - 1), 0); };
  for (let pass = 0; pass < 6 && hits() > 0; pass++) {
    for (let i = 0; i < prot.length && hits() > 0; i++) {
      const before = hits(), cur = idx[i];
      for (let k = 0; k < tbl[prot[i]].length; k++) { if (k === cur) continue; idx[i] = k; if (hits() < before) break; idx[i] = cur; }
    }
  }
  const dna = codons().join("");
  return { dna, gc: gcPct(dna), remaining_sites: hits() };
}

/* ---------- protein hydropathy ---------- */
const KD = { A: 1.8, R: -4.5, N: -3.5, D: -3.5, C: 2.5, Q: -3.5, E: -3.5, G: -0.4, H: -3.2, I: 4.5, L: 3.8, K: -3.9, M: 1.9, F: 2.8, P: -1.6, S: -0.8, T: -0.7, W: -0.9, Y: -1.3, V: 4.2 };
function hydropathy(p, w) { const out = []; for (let i = 0; i + w <= p.length; i++) { let s = 0; for (let k = 0; k < w; k++) s += KD[p[i + k]] || 0; out.push(s / w); } return out; }

/* ---------- PDB parsing and 3D analysis ---------- */
const AA3 = { ALA: "A", ARG: "R", ASN: "N", ASP: "D", CYS: "C", GLN: "Q", GLU: "E", GLY: "G", HIS: "H", ILE: "I", LEU: "L", LYS: "K", MET: "M", PHE: "F", PRO: "P", SER: "S", THR: "T", TRP: "W", TYR: "Y", VAL: "V" };
const MAXASA = { A: 129, R: 274, N: 195, D: 193, C: 167, E: 223, Q: 225, G: 104, H: 224, I: 197, L: 201, K: 236, M: 224, F: 240, P: 159, S: 155, T: 172, W: 285, Y: 263, V: 174 };
function parsePDB(text) {
  const atoms = [], resMap = new Map(), residues = [];
  for (const line of String(text).split(/\r?\n/)) {
    if (line.startsWith("ENDMDL")) break;
    if (!line.startsWith("ATOM")) continue;
    const alt = line[16]; if (alt !== " " && alt !== "A") continue;
    const resn = line.slice(17, 20).trim(); if (!AA3[resn]) continue;
    const name = line.slice(12, 16).trim(), el = (line.slice(76, 78).trim() || name.replace(/[^A-Za-z]/g, "")[0] || "C").toUpperCase();
    if (el === "H" || el === "D") continue;
    const a = { name, resn, chain: line[21] || "_", resi: parseInt(line.slice(22, 26), 10), ic: line[26].trim(), x: +line.slice(30, 38), y: +line.slice(38, 46), z: +line.slice(46, 54), b: parseFloat(line.slice(60, 66)), el, line };
    if (![a.x, a.y, a.z].every(Number.isFinite)) continue;
    const key = a.chain + a.resi + a.ic; let r = resMap.get(key);
    if (!r) { r = { key, chain: a.chain, resi: a.resi, ic: a.ic, resn, aa: AA3[resn], atoms: [], sasa: 0 }; resMap.set(key, r); residues.push(r); }
    a.res = r; r.atoms.push(a); atoms.push(a);
  }
  return { atoms, residues, byKey: resMap };
}
function spatialHash(atoms, cell) {
  const m = new Map(), key = (x, y, z) => x + "," + y + "," + z;
  atoms.forEach((a, i) => { const k = key(Math.floor(a.x / cell), Math.floor(a.y / cell), Math.floor(a.z / cell)); (m.get(k) || m.set(k, []).get(k)).push(i); });
  return a => { const cx = Math.floor(a.x / cell), cy = Math.floor(a.y / cell), cz = Math.floor(a.z / cell), out = [];
    for (let x = -1; x <= 1; x++) for (let y = -1; y <= 1; y++) for (let z = -1; z <= 1; z++) { const l = m.get(key(cx + x, cy + y, cz + z)); if (l) for (const i of l) out.push(i); } return out; };
}
const RAD = { C: 1.7, N: 1.55, O: 1.52, S: 1.8 };
function computeSASA(model, probe = 1.4, n = 92) {
  const { atoms, residues } = model; if (atoms.length > 60000) throw new Error("Structure has more than 60,000 heavy atoms; trim it to one assembly.");
  const pts = []; const ga = Math.PI * (3 - Math.sqrt(5));
  for (let i = 0; i < n; i++) { const y = 1 - 2 * (i + 0.5) / n, r = Math.sqrt(1 - y * y), t = ga * i; pts.push([Math.cos(t) * r, y, Math.sin(t) * r]); }
  const rad = atoms.map(a => RAD[a.el] || 1.8), near = spatialHash(atoms, 2 * (1.8 + probe) + 0.1);
  residues.forEach(r => r.sasa = 0);
  atoms.forEach((a, i) => {
    const R = rad[i] + probe, cand = near(a).filter(j => j !== i && ((atoms[j].x - a.x) ** 2 + (atoms[j].y - a.y) ** 2 + (atoms[j].z - a.z) ** 2) < (rad[j] + R) ** 2);
    let free = 0;
    for (const p of pts) {
      const x = a.x + R * p[0], y = a.y + R * p[1], z = a.z + R * p[2]; let ok = true;
      for (const j of cand) { const b = atoms[j], rr = rad[j] + probe; if ((b.x - x) ** 2 + (b.y - y) ** 2 + (b.z - z) ** 2 < rr * rr) { ok = false; break; } }
      if (ok) free++;
    }
    a.res.sasa += 4 * Math.PI * R * R * free / n;
  });
  residues.forEach(r => r.rel = MAXASA[r.aa] ? r.sasa / MAXASA[r.aa] : 0);
  return residues.reduce((s, r) => s + r.sasa, 0);
}
function dihedral(p0, p1, p2, p3) {
  const b0 = [p0.x - p1.x, p0.y - p1.y, p0.z - p1.z], b1 = [p2.x - p1.x, p2.y - p1.y, p2.z - p1.z], b2 = [p3.x - p2.x, p3.y - p2.y, p3.z - p2.z];
  const n = Math.hypot(...b1), u = b1.map(v => v / n), dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const v = b0.map((x, i) => x - dot(b0, u) * u[i]), w = b2.map((x, i) => x - dot(b2, u) * u[i]);
  const cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
  return Math.atan2(dot(cr, w), dot(v, w)) * 180 / Math.PI;
}
const atomOf = (r, n) => r && r.atoms.find(a => a.name === n);
const dist = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
function ramachandran(model) {
  const pts = [], rs = model.residues;
  for (let i = 1; i < rs.length - 1; i++) {
    const p = rs[i - 1], r = rs[i], q = rs[i + 1]; if (p.chain !== r.chain || q.chain !== r.chain) continue;
    const C0 = atomOf(p, "C"), N = atomOf(r, "N"), CA = atomOf(r, "CA"), C = atomOf(r, "C"), N2 = atomOf(q, "N");
    if (!(C0 && N && CA && C && N2) || dist(C0, N) > 2 || dist(C, N2) > 2) continue;
    const phi = dihedral(C0, N, CA, C), psi = dihedral(N, CA, C, N2), gp = r.aa === "G" || r.aa === "P";
    const fav = (phi < -20 && phi > -180 && ((psi > -120 && psi < 50) || psi > 90 || psi < -150)) || (phi > 30 && phi < 90 && psi > -20 && psi < 100);
    pts.push({ res: r, phi, psi, outlier: !fav && !gp });
  }
  return pts;
}
function interactions(model) {
  const ono = model.atoms.filter(a => a.el === "N" || a.el === "O"), near = spatialHash(ono, 4.2), hb = [], sb = [];
  const pos = n => ["NZ", "NH1", "NH2", "NE"].includes(n), neg = n => ["OD1", "OD2", "OE1", "OE2"].includes(n);
  ono.forEach((a, i) => near(a).forEach(j => {
    if (j <= i) return; const b = ono[j], d = dist(a, b), ra = a.res, rb = b.res; if (ra === rb) return;
    const sep = ra.chain === rb.chain ? Math.abs(ra.resi - rb.resi) : 99;
    if (d <= 3.4 && sep >= 2 && a.el !== b.el || d <= 3.2 && sep >= 2 && a.el === "O" && b.el === "N") hb.push([a, b, d]);
    if (d <= 4 && ((pos(a.name) && neg(b.name)) || (neg(a.name) && pos(b.name)))) sb.push([a, b, d]);
  }));
  return { hb, sb };
}
function neighbourhood(model, chain, resi, cutoff = 5) {
  const r = model.residues.find(x => x.chain === chain && x.resi === resi); if (!r) return null;
  const near = spatialHash(model.atoms, cutoff), seen = new Map();
  for (const a of r.atoms) for (const j of near(a)) { const b = model.atoms[j]; if (b.res === r) continue; const d = dist(a, b); if (d <= cutoff && (!seen.has(b.res) || seen.get(b.res) > d)) seen.set(b.res, d); }
  return { residue: r, neighbours: [...seen.entries()].map(([res, d]) => ({ res, d })).sort((x, y) => x.d - y.d) };
}
function jacobi(M) {
  const n = 4, A = M.map(r => r.slice()), V = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => +(i === j)));
  for (let it = 0; it < 60; it++) {
    let p = 0, q = 1, mx = 0; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) if (Math.abs(A[i][j]) > mx) { mx = Math.abs(A[i][j]); p = i; q = j; }
    if (mx < 1e-12) break;
    const th = 0.5 * Math.atan2(2 * A[p][q], A[q][q] - A[p][p]), c = Math.cos(th), s = Math.sin(th);
    for (let k = 0; k < n; k++) { const x = A[k][p], y = A[k][q]; A[k][p] = c * x - s * y; A[k][q] = s * x + c * y; }
    for (let k = 0; k < n; k++) { const x = A[p][k], y = A[q][k]; A[p][k] = c * x - s * y; A[q][k] = s * x + c * y; }
    for (let k = 0; k < n; k++) { const x = V[k][p], y = V[k][q]; V[k][p] = c * x - s * y; V[k][q] = s * x + c * y; }
  }
  let b = 0; for (let i = 1; i < n; i++) if (A[i][i] > A[b][b]) b = i;
  return { value: A[b][b], vector: V.map(r => r[b]) };
}
/* Horn/Kabsch superposition of P onto Q (arrays of {x,y,z}); returns rmsd and per-point deviation after fit */
function superpose(P, Q) {
  const n = P.length, cen = A => ({ x: A.reduce((s, a) => s + a.x, 0) / n, y: A.reduce((s, a) => s + a.y, 0) / n, z: A.reduce((s, a) => s + a.z, 0) / n });
  const cp = cen(P), cq = cen(Q), a = P.map(p => [p.x - cp.x, p.y - cp.y, p.z - cp.z]), b = Q.map(p => [p.x - cq.x, p.y - cq.y, p.z - cq.z]);
  const S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]; let ea = 0, eb = 0;
  for (let k = 0; k < n; k++) { for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) S[i][j] += a[k][i] * b[k][j]; ea += a[k][0] ** 2 + a[k][1] ** 2 + a[k][2] ** 2; eb += b[k][0] ** 2 + b[k][1] ** 2 + b[k][2] ** 2; }
  const [Sxx, Sxy, Sxz] = S[0], [Syx, Syy, Syz] = S[1], [Szx, Szy, Szz] = S[2];
  const N4 = [[Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx], [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz], [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy], [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz]];
  const { value, vector: [q0, q1, q2, q3] } = jacobi(N4);
  const R = [[q0*q0+q1*q1-q2*q2-q3*q3, 2*(q1*q2-q0*q3), 2*(q1*q3+q0*q2)], [2*(q1*q2+q0*q3), q0*q0-q1*q1+q2*q2-q3*q3, 2*(q2*q3-q0*q1)], [2*(q1*q3-q0*q2), 2*(q2*q3+q0*q1), q0*q0-q1*q1-q2*q2+q3*q3]];
  const dev = a.map((p, k) => { const r = [0, 1, 2].map(i => R[i][0] * p[0] + R[i][1] * p[1] + R[i][2] * p[2]); return Math.hypot(r[0] - b[k][0], r[1] - b[k][1], r[2] - b[k][2]); });
  return { rmsd: Math.sqrt(Math.max(0, (ea + eb - 2 * value) / n)), dev };
}
function sasaToBfactor(text, model) {
  const map = new Map(); model.residues.forEach(r => map.set(r.chain + r.resi + r.ic, r.rel * 100));
  return String(text).split(/\r?\n/).map(l => { if (!(l.startsWith("ATOM") || l.startsWith("HETATM"))) return l; const k = (l[21] || "_") + parseInt(l.slice(22, 26), 10) + l[26].trim(); const v = map.get(k); return v === undefined ? l : l.slice(0, 60).padEnd(60) + Math.min(v, 999).toFixed(2).padStart(6) + l.slice(66); }).join("\n");
}

/* ---------- mutation helpers for the pipeline ---------- */
const GROUPS = ["AVLIMC", "FWY", "STNQ", "KRH", "DE", "G", "P"];
function describeAA(wt, mt) {
  if (wt === mt) return "synonymous (no amino-acid change)";
  if (mt === "*") return "nonsense (premature stop)"; if (wt === "*") return "stop-loss";
  const cons = GROUPS.some(g => g.includes(wt) && g.includes(mt)), dk = (KD[mt] - KD[wt]).toFixed(1);
  return `${cons ? "conservative" : "non-conservative"} ${wt}→${mt}, hydropathy Δ${dk}` + (("KR".includes(wt) !== "KR".includes(mt)) || ("DE".includes(wt) !== "DE".includes(mt)) ? ", charge change" : "");
}
async function sha256(text) { if (!(globalThis.crypto && crypto.subtle)) return "unavailable (needs https or localhost)"; const b = await crypto.subtle.digest("SHA-256", new TextEncoder().encode(text)); return [...new Uint8Array(b)].map(x => x.toString(16).padStart(2, "0")).join(""); }

const api = { VERSION, T, rc, cleanDNA, translate, parseFasta, findOrfs, enzymeSites, tmNN, bestDuplex, bestHairpin, nw, centerStarMSA, pDistance, nj, newick, optimizeCodons, hydropathy, parsePDB, computeSASA, ramachandran, interactions, neighbourhood, superpose, sasaToBfactor, describeAA, gcPct, mulberry32 };
if (typeof module !== "undefined" && module.exports) module.exports = api;
if (typeof window === "undefined" || typeof document === "undefined") return;
window.BJX = api;

/* ====================== UI ====================== */
const S = { seq: "", fasta: "", pdb: "", model: null, report: null };
const $ = id => document.getElementById(id);
const svgBox = html => `<div style="background:#0b0e14;border:1px solid var(--line);border-radius:9px;padding:8px;overflow:auto;margin:0 0 12px">${html}</div>`;
const btn = (id, label, cls = "") => `<button class="btn ${cls}" id="${id}" type="button">${label}</button>`;
const ta = (id, label, rows = 4, val = "") => `<label for="${id}">${label}</label><textarea class="field" id="${id}" spellcheck="false" style="min-height:${rows * 18}px">${val}</textarea>`;
const inp = (id, label, val, type = "number", extra = "") => `<div><label for="${id}">${label}</label><input class="field" id="${id}" type="${type}" value="${val}" ${extra}></div>`;
const sel = (id, label, opts) => `<div><label for="${id}">${label}</label><select class="field" id="${id}">${opts.map(([v, t]) => `<option value="${v}">${t}</option>`).join("")}</select></div>`;
const out = id => `<div class="result-box" id="${id}" style="min-height:90px"></div>`;
const panel = (title, sub, tag, color, body) => `<section class="panel" style="margin-top:14px"><div class="panel-head"><div><h2>${title}</h2><p>${sub}</p></div><span class="runtime" style="color:var(--${color})">${tag}</span></div><div class="lab-wrap">${body}</div></section>`;
const sendRow = (src) => `<div class="btn-row" style="margin:6px 0 12px"><span style="font-size:10px;opacity:.7;align-self:center">SEND TO:</span>${btn(src + "_toseq", "Sequence tools", "secondary")}${btn(src + "_tomut", "Mutation screener", "secondary")}${btn(src + "_tocrispr", "CRISPR", "secondary")}${btn(src + "_toplasmid", "Plasmid map", "secondary")}</div>`;

const PAGES = [
  { id: "bx_galaxy", icon: "✧", color: "var(--cyan)", title: "PROTEIN GALAXY", intro: "Integrated protein sequence, structure, dynamics and engineering workspace. Existing BIO-jinx tools remain in place and are connected from this division.",
    html: () => `<div class="panel"><div class="panel-head"><div><div class="eyebrow">BIO-JINX DIVISION</div><h2>Protein intelligence workspace</h2><p>Six connected sections · shared structure and sequence workflows</p></div><span class="tag tag-ok">PROTEIN GALAXY</span></div><div class="lab-grid">
      <article class="lab-card"><h3>01 · Protein Sequence Intelligence</h3><p>FASTA, translation and physicochemical characterization.</p><button class="btn" data-goto="sequence">Open sequence tools</button></article>
      <article class="lab-card"><h3>02 · Folding & Hydrophobicity</h3><p>Hydropathy and the new multi-conformation comparison workspace.</p><button class="btn" data-goto="bx_dynamics">Open dynamics engine</button></article>
      <article class="lab-card"><h3>03 · Structure Modelling & Visualization</h3><p>Load PDB or AlphaFold structures and inspect 3D coordinates.</p><button class="btn" data-goto="structure">Open structure viewer</button></article>
      <article class="lab-card"><h3>04 · Structural Integrity</h3><p>Geometry, Ramachandran, solvent accessibility and interaction screening.</p><button class="btn" data-goto="bx_struct">Open integrity analysis</button></article>
      <article class="lab-card"><h3>05 · Protein Engineering</h3><p>Mutation screening and physicochemical substitution context.</p><button class="btn" data-goto="bx_stability">Open mutation intelligence</button></article>
      <article class="lab-card"><h3>06 · Research & Interpretation</h3><p>Export reproducible analysis records and research reports.</p><button class="btn" data-goto="sequence">Open report tools</button></article>
      </div><div class="footnote">Scientific scope: this division distinguishes sequence heuristics, static-structure validation and supplied-trajectory analysis. It does not claim to run molecular dynamics or validated ΔΔG stability prediction.</div></div>` },
  { id: "bx_dynamics", icon: "⌁", color: "var(--cyan)", title: "Folding & Dynamics Engine", intro: "Compare supplied PDB MODEL conformations. This is coordinate analysis, not a molecular-dynamics simulator.",
    html: () => panel("Multi-conformation analysis", "Paste a multi-MODEL PDB trajectory or upload a PDB file containing MODEL / ENDMDL records.", "RMSD · RMSF · Rg", "cyan",
      `<textarea class="field" id="bx_dyn_pdb" rows="9" placeholder="Paste multi-MODEL PDB coordinates here"></textarea><div class="lab-row"><label class="field-label">Or upload PDB</label><input class="field" id="bx_dyn_file" type="file" accept=".pdb,.ent,.txt"></div><div class="btn-row"><button class="btn" id="bx_dyn_run">Analyse conformations</button><button class="btn secondary" id="bx_dyn_csv">Export frame metrics CSV</button></div><div class="lab-msg" id="bx_dyn_msg"></div>` + out("bx_dyn_out") + `<div class="footnote">Frames are paired by chain and Cα residue order. Missing or mismatched residues can bias comparisons; verify correspondence. RMSF is calculated per aligned Cα position across supplied frames. No trajectory time scale is inferred.</div>`) },
  { id: "bx_stability", icon: "⌬", color: "var(--orange)", title: "Stability & Mutation Intelligence", intro: "Map a single amino-acid substitution and report transparent physicochemical changes. Validated ΔΔG prediction is not yet integrated.",
    html: () => panel("Mutation context screener", "Enter a protein sequence and one-based residue substitution.", "SEQUENCE-LEVEL SCREEN", "orange",
      ta("bx_st_seq", "PROTEIN SEQUENCE (20 STANDARD AMINO ACIDS)", 5) + `<div class="lab-row">${inp("bx_st_pos", "POSITION (1-BASED)", 1, "number", 'min="1"')}${sel("bx_st_alt", "NEW AMINO ACID", "ACDEFGHIKLMNPQRSTVWY".split("").map(x => [x,x]))}</div><div class="btn-row">${btn("bx_st_run", "Assess substitution")}${btn("bx_st_csv", "Export result (JSON)", "secondary")}</div><div class="lab-msg" id="bx_st_msg"></div>` + out("bx_st_out") + `<div class="footnote">This is a sequence-level physicochemical comparison only. It does not calculate ΔΔG, infer pathogenicity, or replace structure-aware FoldX/Rosetta-style methods. Results are exploratory.</div>`) },
  { id: "bx_pipeline", icon: "⇉", color: "var(--green)", title: "Pipeline", intro: "One-click chain: FASTA → ORF → mutation → diagnostic enzymes → 3D context, with a reproducible audit trail. Everything runs locally.",
    html: () => panel("Run the integrated pipeline", "FASTA/DNA in, one linked report out.", "LOCAL · REPRODUCIBLE", "green",
      ta("bx_p_in", "FASTA OR DNA (FIRST RECORD IS USED)", 5) +
      `<div class="lab-row">${inp("bx_p_pos", "MUTATION POSITION (1-BASED, OPTIONAL)", "", "number", 'min="1"')}${inp("bx_p_base", "NEW BASE", "", "text", 'maxlength="1"')}${inp("bx_p_orf", "MIN ORF (AA)", 50)}${inp("bx_p_seed", "SEED", 12345)}</div>` +
      `<div class="btn-row">${btn("bx_p_run", "Run pipeline")}${btn("bx_p_json", "Export audit report (JSON)", "secondary")}</div><div class="lab-msg" id="bx_p_msg"></div>` + out("bx_p_out") + sendRow("bx_p") +
      `<div class="footnote">Step 5 uses the structure loaded on the 3D analysis page and assumes ORF residue numbering equals PDB numbering — verify before interpreting.</div>`) },
  { id: "bx_crispr", icon: "✦", color: "var(--pink)", title: "CRISPR guides", intro: "Find guide RNA candidates on both strands for Cas9, Cas12a or SaCas9 and rank them with transparent heuristics.",
    html: () => panel("Guide finder", "Sequence-intrinsic scoring only.", "CAS9 · CAS12A", "pink",
      ta("bx_c_in", "TARGET DNA", 5) + `<div class="lab-row">${sel("bx_c_pam", "NUCLEASE", [["cas9", "SpCas9 (20 nt + NGG)"], ["cas12a", "Cas12a (TTTV + 23 nt)"], ["sacas9", "SaCas9 (21 nt + NNGRRT)"]])}</div>` +
      `<div class="btn-row">${btn("bx_c_run", "Find guides")}</div>` + out("bx_c_out") +
      `<div class="footnote">No genome-wide off-target search is performed. Check specificity with CRISPOR or Cas-OFFinder before ordering.</div>`) },
  { id: "bx_plasmid", icon: "◎", color: "var(--cyan)", title: "Plasmid map", intro: "Circular map with unique cutters and ORFs.",
    html: () => panel("Circular map", "Single cutters are labelled; ORFs are drawn on the inner rings.", "SVG", "cyan",
      ta("bx_m_in", "CIRCULAR DNA", 5) + `<div class="lab-row">${inp("bx_m_orf", "MIN ORF (AA)", 100)}${inp("bx_m_name", "NAME", "plasmid", "text")}</div>` +
      `<div class="btn-row">${btn("bx_m_run", "Draw map")}${btn("bx_m_svg", "Download SVG", "secondary")}</div><div id="bx_m_fig"></div>` + out("bx_m_out") +
      `<div class="footnote">Curated palindromic enzymes only; methylation sensitivity is not modelled. ORFs spanning the origin are not detected.</div>`) },
  { id: "bx_dimer", icon: "⇄", color: "var(--orange)", title: "Primer dimer check", intro: "Nearest-neighbour Tm plus approximate hairpin, self-dimer and cross-dimer ΔG.",
    html: () => panel("Primer pair check", "Ungapped duplex scan; a screening aid, not a replacement for full thermodynamic tools.", "ΔG 37°C", "orange",
      `<div class="lab-row"><div style="flex:1 1 220px">${ta("bx_d_f", "FORWARD PRIMER 5′→3′", 2)}</div><div style="flex:1 1 220px">${ta("bx_d_r", "REVERSE PRIMER 5′→3′", 2)}</div></div>` +
      `<div class="lab-row">${inp("bx_d_na", "Na⁺ (mM)", 50)}${inp("bx_d_conc", "PRIMER (nM)", 250)}</div><div class="btn-row">${btn("bx_d_run", "Check primers")}</div>` + out("bx_d_out") +
      `<div class="footnote">3′-anchored duplexes below about −5 kcal/mol, any duplex below about −9, or hairpins below about −2 involving the 3′ end, are worth redesigning. Thresholds are rules of thumb.</div>`) },
  { id: "bx_msa", icon: "≡", color: "var(--purple)", title: "MSA and tree", intro: "Center-star multiple alignment, conservation and a neighbor-joining tree.",
    html: () => panel("Multiple alignment", "Up to 25 sequences, 1,000 residues each. DNA or protein.", "NJ TREE", "purple",
      ta("bx_a_in", "MULTI-FASTA", 7) + `<div class="btn-row">${btn("bx_a_run", "Align and build tree")}${btn("bx_a_dl", "Download alignment (FASTA)", "secondary")}</div>` + `<div id="bx_a_tree"></div>` + out("bx_a_out") +
      `<div class="footnote">Center-star is a fast approximation using identity scoring (no BLOSUM, no affine gaps), and p-distance NJ ignores multiple substitutions. Use MAFFT/IQ-TREE for publication.</div>`) },
  { id: "bx_codon", icon: "⌬", color: "var(--green)", title: "Codon optimizer", intro: "Back-translate a protein or re-code a CDS for a host, removing chosen restriction sites.",
    html: () => panel("Optimize codons", "Preference rankings are approximate; verify against your host's codon usage table.", "E. COLI · HUMAN · YEAST", "green",
      ta("bx_o_in", "PROTEIN (OR CODING DNA)", 4) + `<div class="lab-row">${sel("bx_o_host", "HOST", [["ecoli", "E. coli"], ["human", "Human"], ["yeast", "S. cerevisiae"]])}${sel("bx_o_mode", "MODE", [["best", "Most preferred codon"], ["sampled", "Seeded sampling"]])}${inp("bx_o_seed", "SEED", 12345)}</div>` +
      `<label for="bx_o_avoid">AVOID SITES (COMMA SEPARATED, e.g. GAATTC,GGATCC)</label><input class="field" id="bx_o_avoid" value="GAATTC,GGATCC">` + `<div class="btn-row">${btn("bx_o_run", "Optimize")}</div>` + out("bx_o_out")) },
  { id: "bx_hydro", icon: "∿", color: "var(--cyan)", title: "Hydropathy", intro: "Kyte–Doolittle sliding-window plot.",
    html: () => panel("Hydropathy profile", "Windows above ~1.6 (w=19) suggest membrane-spanning segments.", "KYTE–DOOLITTLE", "cyan",
      ta("bx_h_in", "PROTEIN", 4) + `<div class="lab-row">${inp("bx_h_w", "WINDOW", 19)}</div><div class="btn-row">${btn("bx_h_run", "Plot")}</div><div id="bx_h_fig"></div>` + out("bx_h_out")) },
  { id: "bx_struct", icon: "⬢", color: "var(--purple)", title: "3D structure analysis", intro: "Quantitative analysis of a PDB or AlphaFold model: Ramachandran, solvent accessibility, interactions, neighbourhoods and superposition. Works with the Structure viewer.",
    html: () => panel("Load and analyse", "Paste PDB text, fetch by ID, or pull from the Structure viewer.", "RAMACHANDRAN · SASA · RMSD", "purple",
      `<div class="lab-row">${inp("bx_s_id", "PDB ID", "1HHO", "text", 'maxlength="4"')}<div style="flex:0 0 auto">${btn("bx_s_fetch", "Fetch from RCSB", "secondary")}</div><div style="flex:0 0 auto">${btn("bx_s_pull", "Pull from viewer text", "secondary")}</div></div>` +
      ta("bx_s_pdb", "PDB TEXT", 5) + `<div class="btn-row">${btn("bx_s_run", "Analyse")}${btn("bx_s_tov", "Colour viewer by burial", "secondary")}</div><div class="lab-msg" id="bx_s_msg"></div><div id="bx_s_fig"></div>` + out("bx_s_out") +
      `<div class="lab-row" style="margin-top:12px">${inp("bx_s_chain", "CHAIN", "A", "text", 'maxlength="1"')}${inp("bx_s_resi", "RESIDUE NUMBER", 1)}${inp("bx_s_cut", "CUTOFF (Å)", 5)}<div style="flex:0 0 auto">${btn("bx_s_nb", "Residue neighbourhood")}</div></div>` + out("bx_s_nbout") +
      `<h3 style="margin:14px 0 6px;font-size:12px">Superposition / RMSD</h3>` + ta("bx_s_pdb2", "SECOND STRUCTURE (PDB TEXT)", 4) + `<div class="lab-row">${inp("bx_s_c1", "CHAIN 1", "A", "text", 'maxlength="1"')}${inp("bx_s_c2", "CHAIN 2", "A", "text", 'maxlength="1"')}<div style="flex:0 0 auto">${btn("bx_s_sup", "Superpose Cα atoms")}</div></div>` + out("bx_s_supout") +
      `<div class="footnote">Ramachandran regions are coarse, not MolProbity. SASA uses Shrake–Rupley (1.4 Å probe) on protein heavy atoms only. Superposition pairs Cα atoms by order, so both chains must have matching residues. Structure prediction is not performed.</div>`) }
];

function openMine(id) {
  document.querySelectorAll(".page").forEach(p => { p.hidden = p.dataset.page !== id; });
  document.querySelectorAll(".nav-item").forEach(n => n.classList.toggle("active", n.dataset.view === id));
  const first = document.querySelector(`[data-page="${id}"] textarea`);
  if (first && !first.value && S.seq && /_(in)$/.test(first.id) && !/bx_(o|h|a)_in/.test(first.id)) first.value = S.seq;
  window.scrollTo({ top: 0, behavior: "smooth" });
}
function setSeq(seq, target) {
  S.seq = seq;
  const dest = { seq: "sequenceInput", mut: "mutSeq", crispr: "bx_c_in", plasmid: "bx_m_in" }[target];
  if (dest && $(dest)) { $(dest).value = seq; $(dest).dispatchEvent(new Event("input", { bubbles: true })); }
  const view = { seq: "sequence", mut: "mutation", crispr: "bx_crispr", plasmid: "bx_plasmid" }[target];
  const nav = document.querySelector(`.nav-item[data-view="${view}"]`); if (nav) nav.click();
}
function download(name, text, type) { const u = URL.createObjectURL(new Blob([text], { type })), a = document.createElement("a"); a.href = u; a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(u), 1500); }
const fail = (id, e) => { $(id).textContent = e.message || String(e); };

function wirePipeline() {
  const run = async () => {
    try {
      const recs = parseFasta($("bx_p_in").value), rec = recs[0]; if (!rec) throw new Error("Enter a FASTA or DNA sequence.");
      let dna = cleanDNA(rec.seq); if (!/^[ACGT]+$/.test(dna)) throw new Error("Pipeline needs an unambiguous A/C/G/T sequence."); if (dna.length > 200000) throw new Error("Limit is 200,000 bp.");
      const minOrf = +$("bx_p_orf").value || 50, seed = +$("bx_p_seed").value || 0, pos = parseInt($("bx_p_pos").value, 10), nb = $("bx_p_base").value.toUpperCase();
      S.seq = dna; const steps = {}, lines = [];
      steps.qc = { id: rec.id, length: dna.length, gc_percent: +gcPct(dna).toFixed(2), records_in_input: recs.length }; lines.push(`1. QC  ${rec.id}: ${dna.length} bp, GC ${steps.qc.gc_percent}%`);
      const orfs = findOrfs(dna, minOrf), orf = orfs[0];
      if (!orf) { lines.push(`2. ORF  none ≥ ${minOrf} aa`); }
      else { const prot = translate(orf.seq); steps.orf = { strand: orf.strand, start: orf.start, end: orf.end, aa: orf.aa, protein: prot.slice(0, 120) }; lines.push(`2. Longest ORF  ${orf.strand} strand, ${orf.start}–${orf.end}, ${orf.aa} aa\n   ${prot.slice(0, 60)}${prot.length > 60 ? "…" : ""}`); }
      let mutDna = dna, codonInfo = null;
      if (Number.isFinite(pos)) {
        if (pos < 1 || pos > dna.length || !/^[ACGT]$/.test(nb)) throw new Error("Mutation needs a valid position and a new base (A/C/G/T).");
        mutDna = dna.slice(0, pos - 1) + nb + dna.slice(pos); steps.mutation = { position: pos, from: dna[pos - 1], to: nb };
        if (orf && pos >= orf.start && pos <= orf.end) {
          const idx = orf.strand === "+" ? pos - orf.start : orf.end - pos, b = orf.strand === "+" ? nb : COMP[nb], c = Math.floor(idx / 3), cod = orf.seq.slice(c * 3, c * 3 + 3);
          const mc = cod.slice(0, idx % 3) + b + cod.slice(idx % 3 + 1), wt = T[cod], mt = T[mc];
          codonInfo = { residue_number: c + 1, wt_codon: cod, mut_codon: mc, wt_aa: wt, mut_aa: mt, effect: describeAA(wt, mt) }; steps.mutation.protein = codonInfo;
          lines.push(`3. Mutation  ${dna[pos - 1]}${pos}${nb}: ${wt}${c + 1}${mt}  (${codonInfo.effect})`);
        } else lines.push(`3. Mutation  ${dna[pos - 1]}${pos}${nb}: outside the longest ORF`);
        const a = enzymeSites(dna, false), b = enzymeSites(mutDna, false), diff = [];
        a.forEach((x, i) => { if (x.n !== b[i].n) diff.push({ enzyme: x.name, site: x.site, original_sites: x.n, mutant_sites: b[i].n, change: b[i].n > x.n ? "gained" : "lost" }); });
        steps.diagnostic_enzymes = diff; lines.push(`4. Diagnostic enzymes  ` + (diff.length ? diff.map(d => `${d.enzyme} ${d.change} (${d.original_sites}→${d.mutant_sites})`).join(", ") : "none of the curated enzymes distinguish the mutant"));
      } else lines.push("3–4. Mutation and enzyme steps skipped (no mutation given)");
      if (codonInfo && S.model) {
        const hit = S.model.residues.filter(r => r.resi === codonInfo.residue_number), r = hit.find(x => x.aa === codonInfo.wt_aa) || hit[0];
        if (r) { const nbh = neighbourhood(S.model, r.chain, r.resi, 5); steps.structure = { chain: r.chain, residue: r.resn + r.resi, matches_wt_aa: r.aa === codonInfo.wt_aa, relative_sasa: +r.rel.toFixed(3), neighbours_within_5A: nbh.neighbours.length };
          lines.push(`5. Structure  ${r.resn}${r.resi} chain ${r.chain}: rSASA ${(r.rel * 100).toFixed(0)}% (${r.rel < 0.2 ? "buried" : "exposed"}), ${nbh.neighbours.length} neighbours ≤5 Å` + (r.aa === codonInfo.wt_aa ? "" : "  ⚠ residue type differs from ORF; numbering likely offset")); }
        else lines.push("5. Structure  loaded model has no residue with that number");
      } else if (codonInfo) lines.push("5. Structure  load and analyse a PDB on the 3D page to add burial context");
      $("bx_p_out").textContent = lines.join("\n\n");
      let sw = "unavailable"; try { sw = await sha256(await (await fetch("./bio-extra.js")).text()); } catch (_) {}
      S.report = { tool: "BIO-jinx", extended_labs_version: VERSION, software_sha256: sw, generated_utc: new Date().toISOString(), seed, input_sha256: await sha256(dna), parameters: { min_orf_aa: minOrf, mutation_position: Number.isFinite(pos) ? pos : null, mutation_base: nb || null }, steps };
      $("bx_p_msg").textContent = "Pipeline complete. The audit report includes version hash, parameters, seed and input hash.";
    } catch (e) { fail("bx_p_out", e); }
  };
  $("bx_p_run").onclick = run;
  $("bx_p_json").onclick = () => S.report ? download("biojinx-pipeline-report.json", JSON.stringify(S.report, null, 2), "application/json") : ($("bx_p_msg").textContent = "Run the pipeline first.");
  const need = () => { const d = cleanDNA(parseFasta($("bx_p_in").value)[0]?.seq || ""); if (!d) throw new Error("Enter a sequence first."); return d; };
  for (const t of ["seq", "mut", "crispr", "plasmid"]) $("bx_p_to" + t).onclick = () => { try { setSeq(need(), t); } catch (e) { $("bx_p_msg").textContent = e.message; } };
}
function wireCrispr() {
  $("bx_c_run").onclick = () => { try {
    const dna = cleanDNA($("bx_c_in").value); if (dna.length < 30 || !/^[ACGT]+$/.test(dna)) throw new Error("Provide at least 30 bp of A/C/G/T.");
    S.seq = dna; const cfg = { cas9: { len: 20, pam: /^[ACGT]GG$/, pl: 3, five: false }, cas12a: { len: 23, pam: /^TTT[ACG]$/, pl: 4, five: true }, sacas9: { len: 21, pam: /^[ACGT][ACGT]G[AG][AG]T$/, pl: 6, five: false } }[$("bx_c_pam").value], hits = [];
    for (const [strand, s] of [["+", dna], ["-", rc(dna)]]) {
      for (let i = 0; i + cfg.len + cfg.pl <= s.length; i++) {
        const pam = cfg.five ? s.slice(i, i + cfg.pl) : s.slice(i + cfg.len, i + cfg.len + cfg.pl); if (!cfg.pam.test(pam)) continue;
        const g = cfg.five ? s.slice(i + cfg.pl, i + cfg.pl + cfg.len) : s.slice(i, i + cfg.len), gc = gcPct(g); let pen = 0; const flags = [];
        if (gc < 40 || gc > 70) { pen += Math.abs(gc - 55) / 2; flags.push("GC"); } if (/TTTT/.test(g)) { pen += 15; flags.push("polyT"); } if (/(.)\1{4,}/.test(g)) { pen += 5; flags.push("homopolymer"); }
        for (let k = 0; k + 4 <= g.length; k++) { const q = rc(g.slice(k, k + 4)); if (g.indexOf(q, k + 4) >= 0) { pen += 3; flags.push("self-comp"); break; } }
        const start = strand === "+" ? (cfg.five ? i + cfg.pl : i) + 1 : dna.length - ((cfg.five ? i + cfg.pl : i) + cfg.len) + 1;
        hits.push({ strand, start, guide: g, pam, gc, flags, score: Math.max(0, Math.round(100 - pen)) });
      }
    }
    hits.sort((a, b) => b.score - a.score || a.start - b.start);
    $("bx_c_out").textContent = hits.length ? `${hits.length} candidates (top 40)\nRANK STRAND  POS   GUIDE${" ".repeat(cfg.len - 4)}PAM     GC%  SCORE  FLAGS\n` + hits.slice(0, 40).map((h, i) => `${String(i + 1).padStart(3)}  ${h.strand}   ${String(h.start).padStart(6)}  ${h.guide}  ${h.pam.padEnd(6)}  ${h.gc.toFixed(0).padStart(3)}  ${String(h.score).padStart(4)}   ${[...new Set(h.flags)].join(",")}`).join("\n") : "No PAM sites found.";
  } catch (e) { fail("bx_c_out", e); } };
}
function wirePlasmid() {
  let svg = "";
  $("bx_m_run").onclick = () => { try {
    const dna = cleanDNA($("bx_m_in").value); if (dna.length < 200 || !/^[ACGT]+$/.test(dna)) throw new Error("Provide at least 200 bp of A/C/G/T."); S.seq = dna;
    const L = dna.length, cx = 260, cy = 260, R = 150, ang = p => 2 * Math.PI * p / L - Math.PI / 2, pt = (r, a) => [cx + r * Math.cos(a), cy + r * Math.sin(a)];
    const arc = (r, p0, p1, w, col) => { const a0 = ang(p0), a1 = ang(p1), [x0, y0] = pt(r, a0), [x1, y1] = pt(r, a1); return `<path d="M${x0.toFixed(1)} ${y0.toFixed(1)} A${r} ${r} 0 ${a1 - a0 > Math.PI ? 1 : 0} 1 ${x1.toFixed(1)} ${y1.toFixed(1)}" fill="none" stroke="${col}" stroke-width="${w}" opacity=".85"/>`; };
    let g = `<circle cx="${cx}" cy="${cy}" r="${R}" fill="none" stroke="#8b97a8" stroke-width="2"/><text x="${cx}" y="${cy - 4}" text-anchor="middle" fill="#d5deea" font-size="14" font-family="monospace">${esc($("bx_m_name").value)}</text><text x="${cx}" y="${cy + 14}" text-anchor="middle" fill="#8b97a8" font-size="11" font-family="monospace">${L} bp</text>`;
    const step = Math.pow(10, Math.floor(Math.log10(L))) / (L / Math.pow(10, Math.floor(Math.log10(L))) < 3 ? 5 : 2);
    for (let p = 0; p < L; p += step) { const [x0, y0] = pt(R - 5, ang(p)), [x1, y1] = pt(R + 5, ang(p)), [tx, ty] = pt(R - 18, ang(p)); g += `<line x1="${x0}" y1="${y0}" x2="${x1}" y2="${y1}" stroke="#8b97a8"/><text x="${tx}" y="${ty + 3}" text-anchor="middle" fill="#697587" font-size="8" font-family="monospace">${p}</text>`; }
    const orfs = findOrfs(dna, +$("bx_m_orf").value || 100).slice(0, 12);
    orfs.forEach(o => { const rr = o.strand === "+" ? R - 30 : R - 42; g += arc(rr, o.start - 1, o.end, 7, o.strand === "+" ? "#3ddc84" : "#ff9f43"); });
    const uniq = enzymeSites(dna, true).filter(e => e.n === 1).sort((a, b) => a.cuts[0] - b.cuts[0]); let lastA = -9, lift = 0;
    uniq.forEach(e => { const a = ang(e.cuts[0]); lift = a - lastA < 0.12 ? lift + 14 : 0; lastA = a; const [x0, y0] = pt(R + 5, a), [x1, y1] = pt(R + 18 + lift, a), [tx, ty] = pt(R + 22 + lift, a), right = Math.cos(a) >= 0;
      g += `<line x1="${x0}" y1="${y0}" x2="${x1}" y2="${y1}" stroke="#4dd0e1"/><text x="${tx}" y="${ty + 3}" text-anchor="${right ? "start" : "end"}" fill="#d5deea" font-size="9" font-family="monospace">${e.name} ${e.cuts[0]}</text>`; });
    svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 520 520" width="100%" style="max-width:520px;background:#0b0e14">${g}</svg>`; $("bx_m_fig").innerHTML = svgBox(svg);
    const all = enzymeSites(dna, true);
    $("bx_m_out").textContent = `Unique cutters: ${uniq.map(e => e.name).join(", ") || "none"}\nNon-cutters: ${all.filter(e => e.n === 0).map(e => e.name).join(", ") || "none"}\nMulti-cutters: ${all.filter(e => e.n > 1).map(e => e.name + "×" + e.n).join(", ") || "none"}\nORFs ≥ ${$("bx_m_orf").value} aa (green forward, orange reverse; top 12):\n` + orfs.map(o => `  ${o.strand} ${o.start}–${o.end} (${o.aa} aa)`).join("\n");
  } catch (e) { fail("bx_m_out", e); } };
  $("bx_m_svg").onclick = () => svg ? download("plasmid-map.svg", svg, "image/svg+xml") : fail("bx_m_out", new Error("Draw a map first."));
}
function wireDimer() {
  $("bx_d_run").onclick = () => { try {
    const f = cleanDNA($("bx_d_f").value), r = cleanDNA($("bx_d_r").value);
    for (const p of [f, r]) if (p.length < 10 || p.length > 60 || !/^[ACGT]+$/.test(p)) throw new Error("Each primer must be 10–60 nt of A/C/G/T.");
    const na = (+$("bx_d_na").value || 50) / 1000, c = (+$("bx_d_conc").value || 250) * 1e-9, fmt = d => d ? `${d.dG} kcal/mol, ${d.len} bp ${d.seg || d.stem}${d.threePrime ? " (involves 3′ end)" : ""}` : "none ≥3 bp";
    const rows = [["Forward hairpin", bestHairpin(f)], ["Reverse hairpin", bestHairpin(r)], ["Forward self-dimer", bestDuplex(f, f)], ["Reverse self-dimer", bestDuplex(r, r)], ["Cross-dimer", bestDuplex(f, r)]];
    const warn = rows.filter(([, d]) => d && ((d.threePrime && d.dG < -5) || d.dG < -9)).map(([n]) => n);
    $("bx_d_out").textContent = `Tm (SantaLucia NN, Na⁺ ${na * 1000} mM, ${Math.round(c * 1e9)} nM)\n  Forward: ${tmNN(f, na, c)} °C  GC ${gcPct(f).toFixed(0)}%\n  Reverse: ${tmNN(r, na, c)} °C  GC ${gcPct(r).toFixed(0)}%\n  ΔTm: ${Math.abs(tmNN(f, na, c) - tmNN(r, na, c)).toFixed(1)} °C\n\n` + rows.map(([n, d]) => `${n.padEnd(20)} ${fmt(d)}`).join("\n") + `\n\n` + (warn.length ? "⚠ Review: " + warn.join(", ") : "No strong 3′-anchored dimer or hairpin flagged.");
  } catch (e) { fail("bx_d_out", e); } };
}
function wireMsa() {
  let fasta = "";
  $("bx_a_run").onclick = () => { try {
    const recs = parseFasta($("bx_a_in").value).map(r => ({ id: r.id.split(/\s/)[0], seq: r.seq.replace(/[^A-Z]/g, "") })); const aln = centerStarMSA(recs), len = aln[0].seq.length;
    fasta = aln.map(r => `>${r.id}\n${r.seq}`).join("\n");
    let cons = ""; for (let k = 0; k < len; k++) { const col = aln.map(r => r.seq[k]); cons += col.every(x => x === col[0] && x !== "-") ? "*" : " "; }
    const idw = Math.max(...aln.map(r => r.id.length)) + 2, blocks = []; for (let s = 0; s < len; s += 60) blocks.push(aln.map(r => r.id.padEnd(idw) + r.seq.slice(s, s + 60)).join("\n") + "\n" + " ".repeat(idw) + cons.slice(s, s + 60));
    const D = pDistance(aln), tree = nj(aln.map(r => r.id), D); $("bx_a_tree").innerHTML = svgBox(treeSVG(tree));
    $("bx_a_out").textContent = `${aln.length} sequences, ${len} columns, ${(cons.match(/\*/g) || []).length} fully conserved\n\n` + blocks.join("\n\n") + `\n\nNewick:\n${newick(tree)};`;
  } catch (e) { fail("bx_a_out", e); } };
  $("bx_a_dl").onclick = () => fasta ? download("alignment.fasta", fasta, "text/plain") : fail("bx_a_out", new Error("Run an alignment first."));
}
function wireCodon() {
  $("bx_o_run").onclick = () => { try {
    let v = $("bx_o_in").value.replace(/^>.*$/gm, "").replace(/\s+/g, "").toUpperCase(), prot = v;
    if (/^[ACGTU]+$/.test(v) && v.length % 3 === 0) prot = translate(v.replace(/U/g, "T")).replace(/\*+$/, ""); if (!prot) throw new Error("Enter a protein or coding DNA.");
    const r = optimizeCodons(prot, $("bx_o_host").value, $("bx_o_avoid").value.split(/[,\s]+/).filter(Boolean), $("bx_o_mode").value, +$("bx_o_seed").value || 0);
    $("bx_o_out").textContent = `Optimized CDS (${r.dna.length} bp, GC ${r.gc.toFixed(1)}%, remaining avoided sites: ${r.remaining_sites}, mode ${$("bx_o_mode").value}, seed ${$("bx_o_seed").value})\n\n${r.dna.match(/.{1,60}/g).join("\n")}\n\nProtein check: ${translate(r.dna) === prot + "*" ? "translation matches input" : "MISMATCH"}`;
    S.seq = r.dna;
  } catch (e) { fail("bx_o_out", e); } };
}
function wireHydro() {
  $("bx_h_run").onclick = () => { try {
    const p = $("bx_h_in").value.replace(/^>.*$/gm, "").replace(/[^A-Za-z]/g, "").toUpperCase(), w = Math.max(3, Math.min(41, +$("bx_h_w").value || 19)); if (p.length < w || /[^ACDEFGHIKLMNPQRSTVWY]/.test(p)) throw new Error(`Provide at least ${w} standard amino acids.`);
    const h = hydropathy(p, w), W = 560, H = 150, x = i => 30 + i * (W - 40) / Math.max(1, h.length - 1), y = v => 75 - v * 14; let g = `<line x1="30" y1="${y(0)}" x2="${W - 10}" y2="${y(0)}" stroke="#697587"/><line x1="30" y1="${y(1.6)}" x2="${W - 10}" y2="${y(1.6)}" stroke="#ff9f43" stroke-dasharray="4"/>`;
    g += `<polyline fill="none" stroke="#4dd0e1" stroke-width="1.5" points="${h.map((v, i) => x(i).toFixed(1) + "," + y(v).toFixed(1)).join(" ")}"/>` + [-4, 0, 4].map(t => `<text x="2" y="${y(t) + 3}" fill="#697587" font-size="9">${t}</text>`).join("");
    $("bx_h_fig").innerHTML = svgBox(`<svg viewBox="0 0 ${W} ${H}" width="100%">${g}</svg>`);
    const hi = []; let st = -1; h.forEach((v, i) => { if (v >= 1.6 && st < 0) st = i; if ((v < 1.6 || i === h.length - 1) && st >= 0) { hi.push(`${st + 1}–${i + w}`); st = -1; } });
    $("bx_h_out").textContent = `Length ${p.length}, window ${w}\nMean hydropathy (GRAVY): ${(p.split("").reduce((s, a) => s + KD[a], 0) / p.length).toFixed(3)}\nWindows ≥ 1.6: ${hi.join(", ") || "none"}`;
  } catch (e) { fail("bx_h_out", e); } };
}
function wireStruct() {
  const load = () => { const t = $("bx_s_pdb").value; if (!/^ATOM/m.test(t)) throw new Error("No ATOM records found."); S.pdb = t; S.model = parsePDB(t); if (!S.model.residues.length) throw new Error("No standard amino-acid residues parsed."); return S.model; };
  $("bx_s_fetch").onclick = async () => { const id = $("bx_s_id").value.trim(); $("bx_s_msg").textContent = "Fetching…"; try { const r = await fetch(`https://files.rcsb.org/download/${encodeURIComponent(id)}.pdb`); if (!r.ok) throw new Error("RCSB returned " + r.status); $("bx_s_pdb").value = await r.text(); $("bx_s_msg").textContent = "Fetched. Only the PDB ID was sent to RCSB."; } catch (e) { $("bx_s_msg").textContent = "Fetch failed: " + e.message; } };
  $("bx_s_pull").onclick = () => { const v = $("stText"); if (v && v.value) { $("bx_s_pdb").value = v.value; $("bx_s_msg").textContent = "Pulled text pasted in the Structure viewer."; } else $("bx_s_msg").textContent = "The Structure viewer has no pasted PDB text. Paste it there or here."; };
  $("bx_s_run").onclick = () => { try {
    const m = load(), total = computeSASA(m), rama = ramachandran(m), ix = interactions(m), buried = m.residues.filter(r => r.rel < 0.2).length, bs = m.atoms.map(a => a.b).filter(Number.isFinite);
    const bins = [90, 70, 50].map((t, i, a) => bs.filter(b => b >= t && (i === 0 || b < a[i - 1])).length), low = bs.filter(b => b < 50).length, out = rama.filter(p => p.outlier);
    const cell = (phi, psi) => [30 + (phi + 180) * 0.5, 190 - (psi + 180) * 0.5];
    let g = `<rect x="30" y="10" width="180" height="180" fill="none" stroke="#697587"/><line x1="120" y1="10" x2="120" y2="190" stroke="#2b3342"/><line x1="30" y1="100" x2="210" y2="100" stroke="#2b3342"/><text x="95" y="205" fill="#697587" font-size="9">φ</text><text x="12" y="104" fill="#697587" font-size="9">ψ</text>`;
    rama.forEach(p => { const [x, y] = cell(p.phi, p.psi); g += `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="1.8" fill="${p.outlier ? "#ff5370" : "#4dd0e1"}"/>`; });
    $("bx_s_fig").innerHTML = svgBox(`<svg viewBox="0 0 230 215" width="260">${g}</svg>`);
    const chains = [...new Set(m.residues.map(r => r.chain))], sorted = [...m.residues].sort((a, b) => b.rel - a.rel);
    $("bx_s_out").textContent = `Chains ${chains.join(",")} · ${m.residues.length} residues · ${m.atoms.length} heavy atoms\nTotal SASA ${total.toFixed(0)} Å² · buried residues (rSASA<20%) ${buried} (${(100 * buried / m.residues.length).toFixed(0)}%)\n\nRamachandran: ${rama.length} residues, ${out.length} coarse outliers (Gly/Pro excluded)\n  ${out.slice(0, 12).map(p => p.res.aa + p.res.resi + p.res.chain).join(" ") || "none"}\n\nInteractions (distance-based): ${ix.hb.length} H-bond candidates, ${ix.sb.length} salt bridges\n  ${ix.sb.slice(0, 8).map(([a, b, d]) => `${a.res.resn}${a.res.resi}-${b.res.resn}${b.res.resi} ${d.toFixed(1)}Å`).join("\n  ") || "no salt bridges"}\n\nB-factor bins (pLDDT if AlphaFold): ≥90 ${bins[0]}, 70–90 ${bins[1]}, 50–70 ${bins[2]}, <50 ${low} atoms\n\nMost exposed: ${sorted.slice(0, 8).map(r => r.aa + r.resi + r.chain + " " + (r.rel * 100).toFixed(0) + "%").join(", ")}\nMost buried: ${sorted.slice(-8).reverse().map(r => r.aa + r.resi + r.chain + " " + (r.rel * 100).toFixed(0) + "%").join(", ")}`;
  } catch (e) { fail("bx_s_out", e); } };
  $("bx_s_tov").onclick = () => { try {
    const m = S.model && S.pdb === $("bx_s_pdb").value ? S.model : load(); computeSASA(m); const t = sasaToBfactor(S.pdb, m), v = $("stText");
    if (!v || !$("stLoadText")) throw new Error("Structure viewer controls not found."); v.value = t; $("stLoadText").click(); const c = $("stColor"); if (c) { c.value = "b"; c.dispatchEvent(new Event("change", { bubbles: true })); }
    document.querySelector('.nav-item[data-view="structure"]').click(); $("stMsg") && ($("stMsg").textContent += " Relative SASA (%) stored as B-factor: low = buried.");
  } catch (e) { $("bx_s_msg").textContent = e.message; } };
  $("bx_s_nb").onclick = () => { try {
    const m = S.model || load(); if (!m.residues[0].rel && m.residues[0].rel !== 0) computeSASA(m); const r = neighbourhood(m, $("bx_s_chain").value.toUpperCase() || "A", +$("bx_s_resi").value, +$("bx_s_cut").value || 5); if (!r) throw new Error("Residue not found."); const x = r.residue;
    $("bx_s_nbout").textContent = `${x.resn}${x.resi} chain ${x.chain}  rSASA ${(x.rel * 100).toFixed(0)}% (${x.rel < 0.2 ? "buried" : "exposed"})\n${r.neighbours.length} residues within ${$("bx_s_cut").value} Å:\n` + r.neighbours.map(n => `  ${n.res.resn}${n.res.resi}${n.res.chain}  ${n.d.toFixed(2)} Å`).join("\n");
  } catch (e) { fail("bx_s_nbout", e); } };
  $("bx_s_sup").onclick = () => { try {
    const A = parsePDB($("bx_s_pdb").value), B = parsePDB($("bx_s_pdb2").value), ca = (m, c) => m.residues.filter(r => r.chain === c.toUpperCase() && atomOf(r, "CA")), ra = ca(A, $("bx_s_c1").value || "A"), rb = ca(B, $("bx_s_c2").value || "A");
    const n = Math.min(ra.length, rb.length); if (n < 3) throw new Error("Need at least 3 Cα pairs."); const res = superpose(ra.slice(0, n).map(r => atomOf(r, "CA")), rb.slice(0, n).map(r => atomOf(r, "CA")));
    const worst = res.dev.map((d, i) => [d, i]).sort((x, y) => y[0] - x[0]).slice(0, 8);
    $("bx_s_supout").textContent = `Cα pairs: ${n}${ra.length !== rb.length ? `  ⚠ chains differ in length (${ra.length} vs ${rb.length}); paired by order from the start` : ""}\nRMSD: ${res.rmsd.toFixed(3)} Å\nLargest deviations: ${worst.map(([d, i]) => `${ra[i].aa}${ra[i].resi}↔${rb[i].aa}${rb[i].resi} ${d.toFixed(2)}Å`).join(", ")}`;
  } catch (e) { fail("bx_s_supout", e); } };
}

function wireProteinGalaxy() {
  document.querySelectorAll('[data-goto]').forEach(b => b.addEventListener('click', () => {
    const id = b.dataset.goto; const nav = document.querySelector(`.nav-item[data-view="${id}"]`); if (nav) nav.click();
  }));
  const dynFile = $("bx_dyn_file"), dynInput = $("bx_dyn_pdb"), dynMsg = $("bx_dyn_msg"); let dynRows = [];
  if (dynFile) dynFile.addEventListener('change', async e => { const f=e.target.files[0]; if(f) dynInput.value=await f.text(); });
  if ($("bx_dyn_run")) $("bx_dyn_run").onclick = () => {
    try {
      const raw=dynInput.value; if(!raw.trim()) throw new Error('Paste or upload a multi-MODEL PDB first.');
      const chunks=raw.split(/^ENDMDL\s*$/m).map(x=>x.replace(/^MODEL[^\n]*\n/m,'')).filter(x=>/^ATOM/m.test(x));
      const models=chunks.length>1?chunks: [raw]; if(models.length<2) throw new Error('At least two coordinate frames are required. Separate frames with MODEL / ENDMDL records.');
      if(models.length>500) throw new Error('Limit: 500 frames per run.');
      const frames=models.map((t,i)=>{const m=parsePDB(t);const ca=m.residues.map(r=>r.atoms.find(a=>a.name==='CA')).filter(Boolean);if(ca.length<3)throw new Error(`Frame ${i+1} has fewer than 3 C-alpha atoms.`);return ca;});
      const n=Math.min(...frames.map(x=>x.length)); if(n<3) throw new Error('Insufficient matching C-alpha coordinates.');
      const base=frames[0].slice(0,n), aligned=frames.map(f=>f.slice(0,n));
      const rmsd=aligned.map((f,i)=>i===0?0:superpose(base,f).rmsd);
      const rg=aligned.map(f=>{const c={x:f.reduce((s,a)=>s+a.x,0)/n,y:f.reduce((s,a)=>s+a.y,0)/n,z:f.reduce((s,a)=>s+a.z,0)/n};return Math.sqrt(f.reduce((s,a)=>s+(a.x-c.x)**2+(a.y-c.y)**2+(a.z-c.z)**2,0)/n);});
      const per=[]; for(let k=0;k<n;k++){const pts=aligned.map(f=>f[k]);const c={x:pts.reduce((s,a)=>s+a.x,0)/pts.length,y:pts.reduce((s,a)=>s+a.y,0)/pts.length,z:pts.reduce((s,a)=>s+a.z,0)/pts.length};per.push(Math.sqrt(pts.reduce((s,a)=>s+(a.x-c.x)**2+(a.y-c.y)**2+(a.z-c.z)**2,0)/pts.length));}
      const rmsf=Math.sqrt(per.reduce((s,x)=>s+x*x,0)/per.length); dynRows=aligned.map((_,i)=>({frame:i+1,ca_atoms:n,rmsd_A:+rmsd[i].toFixed(4),radius_gyration_A:+rg[i].toFixed(4)}));
      const mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
      $("bx_dyn_out").textContent=`Frames analysed: ${frames.length}\nC-alpha positions compared per frame: ${n}\nRMSD to frame 1: mean ${mean(rmsd).toFixed(3)} Å · max ${Math.max(...rmsd).toFixed(3)} Å\nRadius of gyration: ${Math.min(...rg).toFixed(3)}–${Math.max(...rg).toFixed(3)} Å\nGlobal C-alpha RMSF: ${rmsf.toFixed(3)} Å\n\nHighest per-position fluctuations (frame-wise coordinate spread):\n${per.map((v,i)=>({i:i+1,v})).sort((a,b)=>b.v-a.v).slice(0,10).map(x=>`Position ${x.i}: ${x.v.toFixed(3)} Å`).join('\n')}\n\nInterpretation: coordinate variability across the supplied frames; no physical timescale or simulation validity is inferred.`;
      dynMsg.textContent='Analysis complete. Check residue correspondence before interpreting.';
    } catch(e){dynMsg.textContent=e.message;$("bx_dyn_out").textContent='';}
  };
  if ($("bx_dyn_csv")) $("bx_dyn_csv").onclick=()=>{if(!dynRows.length){dynMsg.textContent='Run the analysis first.';return;}download('protein_dynamics_frame_metrics.csv','frame,ca_atoms,rmsd_A,radius_gyration_A\n'+dynRows.map(r=>`${r.frame},${r.ca_atoms},${r.rmsd_A},${r.radius_gyration_A}`).join('\n'),'text/csv');};
  let stabilityResult=null;
  if ($("bx_st_run")) $("bx_st_run").onclick=()=>{
    try{
      const seq=$("bx_st_seq").value.toUpperCase().replace(/[\s*]/g,''); if(!seq||!/^[ACDEFGHIKLMNPQRSTVWY]+$/.test(seq)) throw new Error('Use only the 20 standard amino-acid one-letter codes.');
      const pos=Number($("bx_st_pos").value), alt=$("bx_st_alt").value, wt=seq[pos-1]; if(!Number.isInteger(pos)||pos<1||pos>seq.length) throw new Error('Position is outside the sequence.'); if(wt===alt) throw new Error('Choose a different amino acid from the current residue.');
      const groups={nonpolar:'AVILMFWP',polar:'STNQCY',positive:'KRH',negative:'DE',special:'G'};
      const group=a=>Object.keys(groups).find(k=>groups[k].includes(a));
      const kd={A:1.8,R:-4.5,N:-3.5,D:-3.5,C:2.5,Q:-3.5,E:-3.5,G:-0.4,H:-3.2,I:4.5,L:3.8,K:-3.9,M:1.9,F:2.8,P:-1.6,S:-0.8,T:-0.7,W:-0.9,Y:-1.3,V:4.2};
      const change={position:pos,reference:wt,alternate:alt,sequence_length:seq.length,group_change:`${group(wt)} → ${group(alt)}`,kyte_doolittle_delta:+(kd[alt]-kd[wt]).toFixed(2),mutant_sequence:seq.slice(0,pos-1)+alt+seq.slice(pos)};
      const polarity={A:'nonpolar',V:'nonpolar',I:'nonpolar',L:'nonpolar',M:'nonpolar',F:'nonpolar',W:'nonpolar',P:'nonpolar',G:'nonpolar',S:'polar',T:'polar',N:'polar',Q:'polar',C:'polar',Y:'polar',K:'positive',R:'positive',H:'positive',D:'negative',E:'negative'};
      change.polarity_change=`${polarity[wt]} → ${polarity[alt]}`;
      stabilityResult={application:'BIO-jinx PROTEIN GALAXY',analysis:'sequence-level substitution context',scope_note:'Exploratory physicochemical comparison; no structure-aware ΔΔG prediction or pathogenicity assessment.',...change};
      $("bx_st_out").textContent=`${wt}${pos}${alt}\nLength: ${seq.length} aa\nResidue class: ${change.group_change}\nPolarity: ${change.polarity_change}\nKyte–Doolittle hydropathy change (mutant − wild type): ${change.kyte_doolittle_delta}\n\nThis substitution changes the local sequence at position ${pos}. The direction and magnitude of any stability effect cannot be concluded from these sequence properties alone.`;
      $("bx_st_msg").textContent='Sequence-level comparison complete; no ΔΔG value was generated.';
    }catch(e){$("bx_st_msg").textContent=e.message;$("bx_st_out").textContent='';stabilityResult=null;}
  };
  if ($("bx_st_csv")) $("bx_st_csv").onclick=()=>{if(!stabilityResult){$("bx_st_msg").textContent='Run the substitution analysis first.';return;}download('protein_mutation_context.json',JSON.stringify(stabilityResult,null,2),'application/json');};
}

function init() {
  const nav = document.querySelector(".nav-list"), firstPage = document.querySelector(".page"); if (!nav || !firstPage) return;
  const main = firstPage.parentElement, sep = document.createElement("div"); sep.textContent = "EXTENDED LABS"; sep.style.cssText = "font:9px var(--mono);letter-spacing:.12em;opacity:.55;padding:10px 12px 4px"; nav.appendChild(sep);
  PAGES.forEach(p => {
    const b = document.createElement("button"); b.className = "nav-item"; b.type = "button"; b.dataset.view = p.id; b.innerHTML = `<span class="nav-icon" style="color:${p.color}">${p.icon}</span><span class="nav-text">${p.title}</span>`; b.addEventListener("click", () => openMine(p.id)); nav.appendChild(b);
    const s = document.createElement("section"); s.className = "page"; s.dataset.page = p.id; s.hidden = true; s.innerHTML = `<div class="eyebrow">Extended labs / ${p.title}</div><h1>${p.title}</h1><p class="page-intro">${p.intro}</p>${p.html()}`; main.appendChild(s);
  });
  document.querySelectorAll(".nav-item").forEach(n => { if (!n.dataset.view.startsWith("bx_")) n.addEventListener("click", () => { document.querySelectorAll('.page[data-page^="bx_"]').forEach(p => p.hidden = true); }); });
  wirePipeline(); wireCrispr(); wirePlasmid(); wireDimer(); wireMsa(); wireCodon(); wireHydro(); wireStruct(); wireProteinGalaxy();
}
if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init); else init();
})();
