import fs from "node:fs";
import assert from "node:assert/strict";
const mod = { exports: {} };
new Function("module", fs.readFileSync(new URL("../public/bio-extra.js", import.meta.url), "utf8"))(mod);
const B = mod.exports;
const near = (a, b, t, m) => assert.ok(Math.abs(a - b) <= t, `${m}: ${a} vs ${b}`);

// sequence basics
assert.equal(B.translate("ATGGCCTAA"), "MA*");
assert.equal(B.rc("AACG"), "CGTT");
const orf = B.findOrfs("CCATGAAATTTGGGCCCTAGAA", 3)[0]; assert.equal(orf.aa, 5); assert.equal(orf.start, 3);
const rev = B.findOrfs(B.rc("CCATGAAATTTGGGCCCTAGAA"), 3)[0]; assert.equal(rev.strand, "-"); assert.equal(rev.aa, 5);
// restriction (circular site across origin)
assert.equal(B.enzymeSites("AATTCAAAAAAAAAAG", true).find(e => e.name === "EcoRI").n, 1);
// Tm in a sensible range, GC-rich > AT-rich
assert.ok(B.tmNN("GCGCGCGCGCGCGCGCGC") > B.tmNN("ATATATATATATATATAT"));
near(B.tmNN("AGCGGATAACAATTTCACACAGGA"), 55, 6, "Tm plausible");
// dimers: self-complementary primer must produce a strong 3'-anchored duplex
const sd = B.bestDuplex("CGCGAATTCGCG", "CGCGAATTCGCG"); assert.ok(sd && sd.dG < -5 && sd.threePrime);
assert.equal(B.bestDuplex("AAAAAAAAAA", "AAAAAAAAAA"), null);
assert.ok(B.bestHairpin("GGGGAAAACCCC").dG < 0);
// MSA + NJ
const aln = B.centerStarMSA([{ id: "a", seq: "ACGTACGTAC" }, { id: "b", seq: "ACGTTCGTAC" }, { id: "c", seq: "ACGTACGAC" }, { id: "d", seq: "TTGTACGTAC" }]);
assert.ok(aln.every(r => r.seq.length === aln[0].seq.length));
assert.equal(aln.map(r => r.seq.replace(/-/g, "")).join(), "ACGTACGTAC,ACGTTCGTAC,ACGTACGAC,TTGTACGTAC");
const tree = B.nj(aln.map(r => r.id), B.pDistance(aln)); assert.ok(/^\(.*\)$/.test(B.newick(tree)));
// codon optimizer: round-trip and site avoidance
const o = B.optimizeCodons("MEFGSK", "ecoli", ["GAATTC"], "best", 1); assert.equal(B.translate(o.dna), "MEFGSK*"); assert.equal(o.remaining_sites, 0);
assert.equal(B.optimizeCodons("MAAAKL", "human", [], "sampled", 7).dna, B.optimizeCodons("MAAAKL", "human", [], "sampled", 7).dna);
// geometry: superposition of a rotated copy must give ~0 RMSD
const P = Array.from({ length: 30 }, (_, i) => ({ x: Math.sin(i) * 5, y: Math.cos(i * 1.3) * 4, z: i * 0.7 }));
const th = 0.8, Q = P.map(p => ({ x: p.x * Math.cos(th) - p.y * Math.sin(th) + 3, y: p.x * Math.sin(th) + p.y * Math.cos(th) - 2, z: p.z + 1 }));
near(B.superpose(P, Q).rmsd, 0, 1e-6, "rigid RMSD");
Q[5].x += 3; assert.ok(B.superpose(P, Q).rmsd > 0.3);
// SASA: one isolated alanine-like atom set -> sphere area 4*pi*(1.7+1.4)^2 for an isolated carbon
const line = (n, name, el, x) => `ATOM  ${String(n).padStart(5)}  ${name.padEnd(3)} ALA A   1    ${x.toFixed(3).padStart(8)}   0.000   0.000  1.00 50.00           ${el}`;
const m = B.parsePDB(line(1, "CB", "C", 0)); const tot = B.computeSASA(m); near(tot, 4 * Math.PI * 3.1 ** 2, 0.5, "isolated sphere SASA");
const m2 = B.parsePDB(line(1, "CB", "C", 0) + "\n" + line(2, "CA", "C", 1.5)); assert.ok(B.computeSASA(m2) < 2 * tot);
// mutation description
assert.match(B.describeAA("K", "E"), /charge change/); assert.match(B.describeAA("L", "I"), /conservative/); assert.match(B.describeAA("W", "*"), /nonsense/);
console.log("bio-extra tests passed");
