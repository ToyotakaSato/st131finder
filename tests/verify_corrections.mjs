/* Verification tests for the corrections introduced in ST131Finder v1.4.0.
 *
 * Each test fails on releases up to v1.3.0 and passes on v1.4.0. They exercise
 * the algorithm functions directly, extracted from the released HTML, so that
 * what is tested is the distributed code rather than a copy of it.
 *
 *   node tests/verify_corrections.mjs [path/to/st131finder-vX.Y.Z.html]
 *
 * Default target: the newest st131finder-v*.html beside the repository root.
 */
import fs from 'node:fs';
import path from 'node:path';
import os from 'node:os';
import { pathToFileURL } from 'node:url';

const MARK = '/* ============================ assay definitions ============================ */';
const NAMES = ['findSites','pcr','qrdr','qrdrInterp','amrScan','bloomOfGenome','ALLASSAYS',
               'ASSAYS','callClade','lineage','bsub','rc','famOf'];
/* Symbols absent from an older release resolve to null rather than failing the
   module load, so this suite can be pointed at any release and report which
   checks that release does not satisfy. */
const EXPORTS = 'const __api={' +
  NAMES.map(n => `${n}: typeof ${n}==="undefined"?null:${n}`).join(',') +
  '}; export default __api;';

function targetFile() {
  if (process.argv[2]) return process.argv[2];
  const root = path.resolve(path.dirname(new URL(import.meta.url).pathname), '..');
  const c = fs.readdirSync(root).filter(f => /^st131finder-v.*\.html$/.test(f)).sort();
  if (!c.length) throw new Error('no st131finder-v*.html found; pass the path as an argument');
  return path.join(root, c[c.length - 1]);
}

async function loadCore(file) {
  const html = fs.readFileSync(file, 'utf8');
  const i = html.indexOf(MARK);
  const j = html.indexOf('let DB=null', i);
  if (i < 0 || j < 0) throw new Error('algorithm region not found in ' + file);
  const src = '"use strict";\nconst VERSION={v:"test",built:"test",algo:"",db:""};\n' +
              html.slice(i, j) + '\n' + EXPORTS + '\n';
  const tmp = path.join(fs.mkdtempSync(path.join(os.tmpdir(), 'st131f-')), 'core.mjs');
  fs.writeFileSync(tmp, src);
  return (await import(pathToFileURL(tmp).href)).default;
}

const rnd = n => { const a = new Array(n); for (let i = 0; i < n; i++) a[i] = 'ACGT'[(Math.random() * 4) | 0]; return a.join(''); };
const alt = c => 'ACGT'.split('').find(x => x !== c);

let pass = 0, fail = 0;
const ok = (cond, name, detail) => {
  if (cond) { pass++; console.log(`  PASS  ${name}`); }
  else { fail++; console.log(`  FAIL  ${name}${detail ? '  [' + detail + ']' : ''}`); }
};

const file = targetFile();
const m = await loadCore(file);
console.log(`ST131Finder correction tests\ntarget: ${file}\n`);

/* 1 - seed search recovers every site the band-calling rule admits */
console.log('1. Seed search');
{
  const a = m.ASSAYS.find(x => x.k === 'ST');
  const mut = a.F.slice(0, 5) + (a.F[5] === 'A' ? 'T' : 'A') + a.F.slice(6);
  const mk = f => { const s = rnd(300) + f + rnd(a.size - f.length - a.R.length) + m.rc(a.R) + rnd(300);
                    return [{ name: 'c1', seq: s, rcs: m.rc(s) }]; };
  ok(m.pcr(a, mk(a.F)).pos, 'exact region 19 site is positive');
  ok(m.pcr(a, mk(mut)).pos, 'region 19 site with a substitution at position 6 is positive',
     `${a.F} -> ${mut}`);

  let t = 0, miss = 0;
  for (const x of m.ASSAYS) for (let p = 0; p < x.F.length - 1; p++) {
    const f = x.F.slice(0, p) + alt(x.F[p]) + x.F.slice(p + 1);
    const s = rnd(200) + f + rnd(Math.max(1, x.size - f.length - x.R.length)) + m.rc(x.R) + rnd(200);
    t++; if (!m.pcr(x, [{ name: 'c', seq: s, rcs: m.rc(s) }]).pos) miss++;
  }
  ok(miss === 0, `every single internal mismatch is recovered (${t - miss}/${t})`);

  let t2 = 0, miss2 = 0;
  for (const x of m.ASSAYS) for (let p = 0; p < x.F.length - 2; p++) {
    const q = x.F.length - 2; if (q === p) continue;
    const f = x.F.split(''); f[p] = alt(f[p]); f[q] = alt(f[q]);
    const s = rnd(200) + f.join('') + rnd(Math.max(1, x.size - x.F.length - x.R.length)) + m.rc(x.R) + rnd(200);
    t2++; if (!m.pcr(x, [{ name: 'c', seq: s, rcs: m.rc(s) }]).pos) miss2++;
  }
  ok(miss2 === 0, `every two-mismatch configuration is recovered (${t2 - miss2}/${t2})`);

  let fp = 0;
  for (const x of m.ASSAYS) {
    const f = x.F.slice(0, -1) + alt(x.F[x.F.length - 1]);
    const s = rnd(200) + f + rnd(Math.max(1, x.size - f.length - x.R.length)) + m.rc(x.R) + rnd(200);
    if (m.pcr(x, [{ name: 'c', seq: s, rcs: m.rc(s) }]).pos) fp++;
  }
  ok(fp === 0, "a 3'-terminal mismatch stays negative");

  let fp3 = 0;
  for (const x of m.ASSAYS) {
    const f = x.F.split(''); [2, 6, 10].forEach(i => { if (i < f.length - 1) f[i] = alt(f[i]); });
    const s = rnd(200) + f.join('') + rnd(Math.max(1, x.size - x.F.length - x.R.length)) + m.rc(x.R) + rnd(200);
    if (m.pcr(x, [{ name: 'c', seq: s, rcs: m.rc(s) }]).pos) fp3++;
  }
  ok(fp3 === 0, 'three internal mismatches stay negative');
}

/* 2 - missing QRDR loci are indeterminate, not susceptible */
console.log('\n2. QRDR with missing loci');
if (!m.qrdrInterp) {
  ok(false, 'interpretation is separated from the observed residues',
     'qrdrInterp() is not present in this release');
} else {
  const seq = 'N'.repeat(1000);
  const q = m.qrdr([{ name: 'c1', seq, rcs: seq }]);
  const i = m.qrdrInterp(q);
  ok(q.gyrA === null && q.parC === null, 'neither locus is recovered from 1,000 N bases');
  ok(i.level === 'indeterminate' && i.nmut === null,
     'interpretation is indeterminate rather than susceptible', i.text);
}

/* 3 - resistance genes are reported one call per locus */
console.log('\n3. Resistance gene locus collapsing');
{
  const dbPath = path.join(path.resolve(path.dirname(new URL(import.meta.url).pathname), '..'), 'src', 'db.json');
  if (!fs.existsSync(dbPath)) {
    console.log('  SKIP  src/db.json not present');
  } else {
    const DB = JSON.parse(fs.readFileSync(dbPath, 'utf8'));
    const pick = DB.amr.find(g => /^blaTEM-1B/i.test(g[0]));
    const s = rnd(20000) + pick[2] + rnd(20000);
    const ctg = [{ name: 'contig_1', seq: s, rcs: m.rc(s) }];
    const out = m.amrScan(DB, ctg, m.bloomOfGenome(ctg));
    ok(out.length === 1, `one locus is reported for one embedded gene (got ${out.length})`);
    ok(!!(out[0] && out[0].gene.startsWith('blaTEM-1B') && out[0].id === 1),
       'the exact allele is the reported call at 100% identity');
    ok(!!(out[0] && out[0].contig === 'contig_1' && out[0].start > 0 && out[0].strand),
       'contig, coordinates and strand are reported');
    ok(!!(out[0] && out[0].alts && out[0].alts.length > 0),
       `other alleles at the same locus are listed as alternatives (${out[0] && out[0].alts ? out[0].alts.length : 0})`);
  }
}

/* 4 - the B0 branch is not asserted from a negative plsB result */
console.log('\n4. Clade B subdivision');
{
  const A = m.ALLASSAYS(), get = k => A.find(x => x.k === k);
  let s = rnd(300);
  for (const k of ['ST', 'B', 'nupC']) { const x = get(k); s += x.F + rnd(Math.max(1, x.size - x.F.length - x.R.length)) + m.rc(x.R) + rnd(300); }
  const ctg = [{ name: 'c1', seq: s, rcs: m.rc(s) }];
  const p = {}; for (const x of A) p[x.k] = m.pcr(x, ctg);
  const b = m.bsub(p);
  ok(b.sub === null, 'plsB-negative with nupC-positive does not return B0', String(b.sub));
  ok(/plsB/.test(b.note || ''), 'the result states what plsB evidence was found');

  let s2 = rnd(300);
  for (const k of ['ST', 'B', 'plsB', 'nupC']) { const x = get(k); s2 += x.F + rnd(Math.max(1, x.size - x.F.length - x.R.length)) + m.rc(x.R) + rnd(300); }
  const ctg2 = [{ name: 'c1', seq: s2, rcs: m.rc(s2) }];
  const p2 = {}; for (const x of A) p2[x.k] = m.pcr(x, ctg2);
  ok(m.bsub(p2).sub === 'B1', 'plsB-positive still returns B1');
}

/* 5 - clade decision pathway is unchanged */
console.log('\n5. Clade decision pathway (regression)');
{
  const A = m.ALLASSAYS(), get = k => A.find(x => x.k === k);
  const build = keys => { let s = rnd(500);
    for (const k of keys) { const x = get(k); s += x.F + rnd(Math.max(1, x.size - x.F.length - x.R.length)) + m.rc(x.R) + rnd(400); }
    return [{ name: 'c1', seq: s, rcs: m.rc(s) }]; };
  const call = keys => { const ctg = build(keys); const p = {};
    for (const x of A) p[x.k] = m.pcr(x, ctg);
    const c = m.callClade(p, null);
    return [c.sub || c.clade, m.lineage(p, { gyrA: { c83: 'L', c87: 'N' }, parC: { c80: 'I', c84: 'V' } }, c)
                                .rows.find(r => /Price/.test(r.tag)).val];
  };
  const cases = [[['ST', 'C', 'C2'], 'C2', 'H30Rx'], [['ST', 'C', 'C1', 'M27'], 'C1-M27', 'H30R'],
                 [['ST', 'C', 'C1'], 'C1-nM27', 'H30R'], [['ST', 'C'], 'C0/C3', 'H30R'],
                 [['ST', 'A'], 'A', null]];
  for (const [keys, clade, price] of cases) {
    const [c, pr] = call(keys);
    ok(c === clade && (price === null || pr === price), `${keys.join('+')} -> ${clade}`, `${c} / ${pr}`);
  }
}

console.log(`\n${pass} passed, ${fail} failed`);
process.exit(fail ? 1 : 0);
