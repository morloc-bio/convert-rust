// Rust implementations of the functions convert specifies: line reading,
// FASTA, FASTQ, GFF3, GTF and BED readers and writers, annotation entries
// and the views from them to bio's types.
//
// Sourced Rust is included into one pool crate with every other module's, so
// every item here is prefixed `cv_` / `Cv`. It names bio-rust's `Bio` types,
// so each native is called with `bioRustAnchor 0` (convert-rust/main.loc).
// Field and tag order follow convert/lib/*.loc.

#[derive(Clone, Debug, PartialEq)]
pub struct CvGffNode {
    pub kind: String,
    pub origin: String,
    pub id: String,
    pub attrs: String,
    pub scores: Vec<Option<f64>>,
    pub phases: Vec<BioPhase>,
    pub created: bool,
}

pub type CvGffRoot = BioRoot<String, CvGffNode>;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct CvGffGeneAnn {
    pub seqid: String,
    pub id: String,
    pub kind: String,
    pub origin: String,
    pub attrs: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct CvGffTxAnn {
    pub id: String,
    pub kind: String,
    pub origin: String,
    pub attrs: String,
}

pub type CvGffGene = BioGene<CvGffGeneAnn, CvGffTxAnn, String>;
pub type CvGffGeneTx = BioGeneTx<CvGffTxAnn, String>;

#[allow(non_snake_case)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CvComplexity {
    pub mixedStrand: bool,
    pub splitFeature: bool,
    pub missingExons: bool,
    pub overlappingExons: bool,
    pub spanMismatch: bool,
    pub multipleCds: bool,
    pub cdsNotInExons: bool,
    pub phaseShift: bool,
    pub underivedLines: bool,
    pub extraChildren: bool,
    pub extraColumns: bool,
    pub anonymousTranscript: bool,
}

#[derive(Clone, Debug)]
pub enum CvGffEntry {
    SimpleCodingGene(CvGffGene),
    SimpleNonCodingGene(CvGffGene),
    ComplexCodingGene(CvComplexity, CvGffRoot),
    ComplexNonCodingGene(CvComplexity, CvGffRoot),
    OtherFeature(CvGffRoot),
}

#[derive(Clone, Debug)]
pub struct CvBed3 {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
}

#[derive(Clone, Debug)]
pub struct CvBed6 {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub name: String,
    pub score: f64,
    pub strand: BioStrand,
}

#[allow(non_snake_case)]
#[derive(Clone, Debug)]
pub struct CvBed12 {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub name: String,
    pub score: f64,
    pub strand: BioStrand,
    pub thickStart: u64,
    pub thickEnd: u64,
    pub rgb: (bool, u8, u8, u8),
    pub blocks: Vec<(u64, u64)>,
}

// Views
// -----

fn cv_child_parts(f: &BioFeature<CvGffNode>, kind: &str) -> Vec<BioSegment> {
    let mut out = Vec::new();
    for c in &f.children {
        if c.ann.kind == kind {
            out.extend_from_slice(&c.parts);
        }
    }
    out
}

// The transcripts of a tree, with their names: the root and then each child
// of the root, in order, that has `exon` children, or `CDS` children but no
// `exon` ones (its exons are then its coding segments). A transcript is
// named by its ID, the root by the gene's ID, and a child without an ID
// `gene:k`, k its position among [root, children...]. `gffEntry` compacts a
// standard gene into exactly these transcripts under the same names.
fn cv_tree_txs(root: &CvGffRoot) -> Vec<(&BioFeature<CvGffNode>, String)> {
    let g = &root.feature;
    let gene = &g.ann.id;
    let mut out = Vec::new();
    let candidates = std::iter::once(g).chain(g.children.iter());
    for (k, t) in candidates.enumerate() {
        let is_tx = t.children.iter().any(|c| c.ann.kind == "exon" || c.ann.kind == "CDS");
        if !is_tx {
            continue;
        }
        if gene.is_empty() {
            panic!("a {} on {} has transcripts but no ID", g.ann.kind, root.ann);
        }
        let name = if k == 0 {
            gene.clone()
        } else if !t.ann.id.is_empty() {
            t.ann.id.clone()
        } else {
            format!("{}:{}", gene, k)
        };
        out.push((t, name));
    }
    out
}

fn cv_tx_exons(t: &BioFeature<CvGffNode>) -> Vec<BioSegment> {
    let exons = cv_child_parts(t, "exon");
    if exons.is_empty() { cv_child_parts(t, "CDS") } else { exons }
}

fn cv_check_dst(dst: i64, seq: &str) {
    if dst < 0 {
        panic!("entryTxModels: sequence {} is not among the genome's sequences", seq);
    }
}

fn cv_tree_tx_models(dst: i64, root: &CvGffRoot) -> Vec<BioTxModel<String>> {
    let txs = cv_tree_txs(root);
    if !txs.is_empty() {
        cv_check_dst(dst, &root.ann);
    }
    txs.into_iter()
        .enumerate()
        .map(|(i, (t, name))| {
            let what = name.clone();
            bio_tx_model(name, &what, i as i64, dst, cv_tx_exons(t), &cv_child_parts(t, "CDS"))
        })
        .collect()
}

// A standard gene's transcript names, as `cv_tree_txs` names them.
fn cv_gene_tx_name(g: &CvGffGene, t: &CvGffGeneTx) -> String {
    if t.ann.id.is_empty() { g.ann.id.clone() } else { t.ann.id.clone() }
}

pub fn cv_entry_tx_models(_bio: i64, dst: i64, e: &CvGffEntry) -> Vec<BioTxModel<String>> {
    match e {
        CvGffEntry::SimpleCodingGene(g) | CvGffEntry::SimpleNonCodingGene(g) => {
            if !g.transcripts.is_empty() {
                cv_check_dst(dst, &g.ann.seqid);
            }
            bio_gene_tx_models_with(dst, g, |_, t| cv_gene_tx_name(g, t), |_, t| cv_gene_tx_name(g, t))
        }
        CvGffEntry::ComplexCodingGene(_, r) | CvGffEntry::ComplexNonCodingGene(_, r) => cv_tree_tx_models(dst, r),
        CvGffEntry::OtherFeature(r) => cv_tree_tx_models(dst, r),
    }
}

pub fn cv_entry_seq(_bio: i64, e: &CvGffEntry) -> String {
    match e {
        CvGffEntry::SimpleCodingGene(g) | CvGffEntry::SimpleNonCodingGene(g) => g.ann.seqid.clone(),
        CvGffEntry::ComplexCodingGene(_, r) | CvGffEntry::ComplexNonCodingGene(_, r) => r.ann.clone(),
        CvGffEntry::OtherFeature(r) => r.ann.clone(),
    }
}

fn cv_first_attr(attrs: &str, keys: &[&str]) -> String {
    let parsed = cv_attrs_parse(attrs);
    for k in keys {
        if let Some(v) = cv_attr_get(&parsed, k) {
            if let Some(x) = v.first() {
                return x.clone();
            }
        }
    }
    String::new()
}

// A gene's name and biotype are looked up record by record: the gene, then
// each transcript followed by its children. Within a record, keys are tried
// in order.
pub fn cv_gff_gene_info(_bio: i64, root: &CvGffRoot) -> Option<BioGeneInfo> {
    let txs = cv_tree_txs(root);
    if txs.is_empty() {
        return None;
    }
    let g = &root.feature;
    let mut records: Vec<&str> = vec![g.ann.attrs.as_str()];
    for (t, _) in &txs {
        if !std::ptr::eq(*t, g) {
            records.push(t.ann.attrs.as_str());
        }
        records.extend(t.children.iter().map(|c| c.ann.attrs.as_str()));
    }
    let pick = |keys: &[&str]| records.iter().map(|c| cv_first_attr(c, keys)).find(|x| !x.is_empty()).unwrap_or_default();
    let name = pick(&["gene_name", "Name"]);
    Some(BioGeneInfo {
        id: g.ann.id.clone(),
        name: if name.is_empty() { g.ann.id.clone() } else { name },
        biotype: pick(&["gene_biotype", "gene_type", "biotype"]),
        txs: txs.into_iter().map(|(_, n)| n).collect(),
    })
}

// Gene models
// -----------

fn cv_is_codon(k: &str) -> bool {
    k == "start_codon" || k == "stop_codon"
}

fn cv_sorted_spans(mut xs: Vec<BioSpan>) -> Vec<BioSpan> {
    xs.sort();
    xs
}

// The spans of `n` bases of `spans` (given in transcript order) starting
// `skip` bases in, in transcript order; fewer when they run out.
fn cv_take_bases(spans: &[BioSpan], minus: bool, mut skip: u64, mut n: u64) -> Vec<BioSpan> {
    let mut out = Vec::new();
    for &(s, e) in spans {
        if n == 0 {
            break;
        }
        let len = e - s;
        if skip >= len {
            skip -= len;
            continue;
        }
        let take = n.min(len - skip);
        if minus {
            out.push((e - skip - take, e - skip));
        } else {
            out.push((s + skip, s + skip + take));
        }
        n -= take;
        skip = 0;
    }
    out
}

// The UTR spans of a coding transcript on either side of its CDS, each in
// transcript order: (five prime, three prime).
fn cv_utr_spans(exons_asc: &[BioSpan], cds: BioSpan, minus: bool) -> (Vec<BioSpan>, Vec<BioSpan>) {
    let (cs, ce) = cds;
    let mut lo = Vec::new();
    let mut hi = Vec::new();
    for &(s, e) in exons_asc {
        if s < cs {
            lo.push((s, e.min(cs)));
        }
        if e > ce {
            hi.push((s.max(ce), e));
        }
    }
    if minus {
        lo.reverse();
        hi.reverse();
        (hi, lo)
    } else {
        (lo, hi)
    }
}

fn cv_phase_of(n: u64) -> BioPhase {
    match n {
        0 => BioPhase::Phase0,
        1 => BioPhase::Phase1,
        _ => BioPhase::Phase2,
    }
}

// Phases of CDS parts in transcript order, derived from the first.
fn cv_derived_phases(parts_tx: &[BioSpan], first: BioPhase) -> Vec<BioPhase> {
    let mut out = Vec::new();
    if first == BioPhase::PhaseNone {
        return out;
    }
    let mut done = 0u64;
    let p0 = first as u64;
    for (i, &(s, e)) in parts_tx.iter().enumerate() {
        if i == 0 {
            out.push(first);
        } else {
            let left = (done + 3 - p0 % 3) % 3;
            out.push(cv_phase_of((3 - left) % 3));
        }
        done += e - s;
    }
    out
}

fn cv_any_flag(c: &CvComplexity) -> bool {
    c.mixedStrand || c.splitFeature || c.missingExons || c.overlappingExons || c.spanMismatch
        || c.multipleCds || c.cdsNotInExons || c.phaseShift || c.underivedLines || c.extraChildren
        || c.extraColumns || c.anonymousTranscript
}

fn cv_tree_has(f: &BioFeature<CvGffNode>, kind: &str) -> bool {
    f.ann.kind == kind || f.children.iter().any(|c| cv_tree_has(c, kind))
}

fn cv_tree_segments(f: &BioFeature<CvGffNode>, out: &mut Vec<BioSegment>) {
    out.extend_from_slice(&f.parts);
    for c in &f.children {
        cv_tree_segments(c, out);
    }
}

// The feature of a built node: parts in transcript order, with scores and
// phases in the same order, each dropped when every line's is '.'.
fn cv_built_feature(node: &CvGffNode, parts: &[BioSegment]) -> BioFeature<CvGffNode> {
    let perm = bio_transcript_order(parts);
    let mut n = node.clone();
    n.scores = bio_permute(&node.scores, &perm);
    n.phases = bio_permute(&node.phases, &perm);
    if n.scores.iter().all(|x| x.is_none()) {
        n.scores.clear();
    }
    if n.phases.iter().all(|&x| x == BioPhase::PhaseNone) {
        n.phases.clear();
    }
    BioFeature { ann: n, parts: bio_permute(parts, &perm), children: Vec::new() }
}

// Checks one transcript -- `t`'s children, with `t` itself absent for a gene
// whose CDS lines sit directly under it -- and builds its model.
fn cv_check_tx(
    t: Option<&BioFeature<CvGffNode>>,
    kids: &[&BioFeature<CvGffNode>],
    gene: &CvGffNode,
    minus: bool,
    c: &mut CvComplexity,
) -> CvGffGeneTx {
    let mut tx = CvGffGeneTx::default();
    match t {
        Some(t) => {
            tx.ann.id = t.ann.id.clone();
            tx.ann.kind = t.ann.kind.clone();
            tx.ann.origin = t.ann.origin.clone();
            tx.ann.attrs = t.ann.attrs.clone();
            if tx.ann.id.is_empty() {
                c.anonymousTranscript = true;
            }
            if t.parts.len() != 1 {
                c.splitFeature = true;
            }
        }
        None => {
            tx.ann.origin = if kids.is_empty() { gene.origin.clone() } else { kids[0].ann.origin.clone() };
        }
    }
    let mut cds_nodes: Vec<&BioFeature<CvGffNode>> = Vec::new();
    let (mut five, mut three, mut generic, mut start, mut stop) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for &k in kids {
        let n = &k.ann;
        if !k.children.is_empty() {
            c.extraChildren = true;
        }
        if !n.scores.is_empty() || n.origin != tx.ann.origin {
            c.extraColumns = true;
        }
        if !n.phases.is_empty() && n.kind != "CDS" {
            if !cv_is_codon(&n.kind) || cv_derived_phases(&bio_spans(k), BioPhase::Phase0) != n.phases {
                c.extraColumns = true;
            }
        }
        match n.kind.as_str() {
            "exon" => {
                if k.parts.len() != 1 {
                    c.splitFeature = true;
                }
                tx.exons.extend(bio_spans(k));
            }
            "CDS" => cds_nodes.push(k),
            "five_prime_UTR" => five.extend(bio_spans(k)),
            "three_prime_UTR" => three.extend(bio_spans(k)),
            "UTR" => generic.extend(bio_spans(k)),
            "start_codon" => start.extend(bio_spans(k)),
            "stop_codon" => stop.extend(bio_spans(k)),
            _ => c.extraChildren = true,
        }
    }
    if t.is_none() {
        for k in &cds_nodes {
            tx.exons.extend(bio_spans(k));
        }
    }
    tx.exons.sort();
    if tx.exons.is_empty() {
        c.missingExons = true;
    }
    for i in 1..tx.exons.len() {
        if tx.exons[i].0 < tx.exons[i - 1].1 {
            c.overlappingExons = true;
        }
    }
    if let Some(t) = t {
        if t.parts.len() == 1 && !tx.exons.is_empty()
            && (t.parts[0].start, t.parts[0].end) != (tx.exons[0].0, tx.exons[tx.exons.len() - 1].1)
        {
            c.spanMismatch = true;
        }
    }
    // CDS lines without an ID are one CDS written line by line.
    let merged;
    if cds_nodes.len() > 1 && cds_nodes.iter().all(|k| k.ann.id.is_empty()) {
        let mut node = cds_nodes[0].ann.clone();
        node.scores.clear();
        node.phases.clear();
        let mut parts = Vec::new();
        for k in &cds_nodes {
            for i in 0..k.parts.len() {
                parts.push(k.parts[i]);
                node.scores.push(if k.ann.scores.is_empty() { None } else { k.ann.scores[i] });
                node.phases.push(if k.ann.phases.is_empty() { BioPhase::PhaseNone } else { k.ann.phases[i] });
            }
        }
        merged = cv_built_feature(&node, &parts);
        cds_nodes = vec![&merged];
    }
    if cds_nodes.len() > 1 {
        c.multipleCds = true;
    }
    let mut exons_tx = tx.exons.clone();
    if minus {
        exons_tx.reverse();
    }
    if cds_nodes.len() == 1 && !tx.exons.is_empty() {
        let cn = cds_nodes[0];
        let cn_spans = bio_spans(cn);
        let cds_asc = cv_sorted_spans(cn_spans.clone());
        let range = (cds_asc[0].0, cds_asc[cds_asc.len() - 1].1);
        let probe = Some(BioCds { ann: cn.ann.id.clone(), range, phase: BioPhase::PhaseNone });
        if bio_cds_spans(&tx.exons, &probe) != cds_asc {
            c.cdsNotInExons = true;
        }
        let first = if cn.ann.phases.is_empty() { BioPhase::PhaseNone } else { cn.ann.phases[0] };
        if !cn.ann.phases.is_empty() && cv_derived_phases(&cn_spans, first) != cn.ann.phases {
            c.phaseShift = true;
        }
        tx.cds = Some(BioCds { ann: cn.ann.id.clone(), range, phase: first });
        let (f5, f3) = cv_utr_spans(&tx.exons, range, minus);
        let mut both = f5.clone();
        both.extend_from_slice(&f3);
        if (!five.is_empty() || !three.is_empty())
            && (cv_sorted_spans(five) != cv_sorted_spans(f5) || cv_sorted_spans(three) != cv_sorted_spans(f3))
        {
            c.underivedLines = true;
        }
        if !generic.is_empty() && cv_sorted_spans(generic) != cv_sorted_spans(both) {
            c.underivedLines = true;
        }
        let cds_tx = &cn_spans;
        if !start.is_empty() && cv_sorted_spans(start) != cv_sorted_spans(cv_take_bases(cds_tx, minus, 0, 3)) {
            c.underivedLines = true;
        }
        if !stop.is_empty() {
            let cds_len: u64 = cds_tx.iter().map(|&(s, e)| e - s).sum();
            let st = cv_sorted_spans(stop);
            let last3 = cds_len >= 3 && st == cv_sorted_spans(cv_take_bases(cds_tx, minus, cds_len - 3, 3));
            let mut before = 0u64;
            for &(s, e) in &exons_tx {
                if minus {
                    before += if e <= range.0 { 0 } else { e - s.max(range.0) };
                } else {
                    before += if s >= range.1 { 0 } else { e.min(range.1) - s };
                }
            }
            let after3 = st == cv_sorted_spans(cv_take_bases(&exons_tx, minus, before, 3));
            if !last3 && !after3 {
                c.underivedLines = true;
            }
        }
    } else if !five.is_empty() || !three.is_empty() || !generic.is_empty() || !start.is_empty() || !stop.is_empty() {
        c.underivedLines = true;
    }
    tx
}

pub fn cv_gff_entry(_bio: i64, r: &CvGffRoot) -> CvGffEntry {
    let g = &r.feature;
    let other = || CvGffEntry::OtherFeature(r.clone());
    if g.children.is_empty() {
        return other();
    }
    let mut txs: Vec<&BioFeature<CvGffNode>> = Vec::new();
    let mut leaves: Vec<&BioFeature<CvGffNode>> = Vec::new();
    for ch in &g.children {
        if ch.children.is_empty() { leaves.push(ch) } else { txs.push(ch) }
    }
    let implicit = txs.is_empty();
    if implicit && !leaves.iter().all(|k| k.ann.kind == "CDS") {
        return other();
    }
    let mut c = CvComplexity::default();
    let mut all = Vec::new();
    cv_tree_segments(g, &mut all);
    let st = all[0].strand;
    if all.iter().any(|p| p.strand != st) {
        c.mixedStrand = true;
    }
    let minus = st == BioStrand::Minus;
    if g.parts.len() != 1 {
        c.splitFeature = true;
    }
    if !g.ann.scores.is_empty() || !g.ann.phases.is_empty() {
        c.extraColumns = true;
    }
    if !implicit && !leaves.is_empty() {
        c.extraChildren = true;
    }
    for t in &txs {
        if !t.ann.scores.is_empty() || !t.ann.phases.is_empty() {
            c.extraColumns = true;
        }
    }
    let mut gene = CvGffGene {
        ann: CvGffGeneAnn {
            seqid: r.ann.clone(),
            id: g.ann.id.clone(),
            kind: g.ann.kind.clone(),
            origin: g.ann.origin.clone(),
            attrs: g.ann.attrs.clone(),
        },
        span: if g.parts.is_empty() { (0, 0) } else { (g.parts[0].start, g.parts[0].end) },
        strand: st,
        transcripts: Vec::new(),
    };
    if implicit {
        gene.transcripts.push(cv_check_tx(None, &leaves, &g.ann, minus, &mut c));
    } else {
        for t in &txs {
            let kids: Vec<&BioFeature<CvGffNode>> = t.children.iter().collect();
            gene.transcripts.push(cv_check_tx(Some(t), &kids, &g.ann, minus, &mut c));
        }
    }
    let coding = cv_tree_has(g, "CDS");
    if cv_any_flag(&c) {
        if coding {
            CvGffEntry::ComplexCodingGene(c, r.clone())
        } else {
            CvGffEntry::ComplexNonCodingGene(c, r.clone())
        }
    } else if coding {
        CvGffEntry::SimpleCodingGene(gene)
    } else {
        CvGffEntry::SimpleNonCodingGene(gene)
    }
}


fn cv_model_leaf(kind: &str, id: &str, origin: &str, st: BioStrand, parts_tx: &[BioSpan], phases: Vec<BioPhase>) -> BioFeature<CvGffNode> {
    BioFeature {
        ann: CvGffNode {
            kind: kind.to_string(),
            origin: origin.to_string(),
            id: id.to_string(),
            attrs: String::new(),
            scores: Vec::new(),
            phases,
            created: false,
        },
        parts: parts_tx.iter().map(|&(a, b)| BioSegment { start: a, end: b, strand: st }).collect(),
        children: Vec::new(),
    }
}

// The tree of a standard gene: the lines a GFF3 has for it.
fn cv_gene_root(g: &CvGffGene) -> CvGffRoot {
    let minus = g.strand == BioStrand::Minus;
    let tx_order = |mut xs: Vec<BioSpan>| {
        if minus {
            xs.reverse();
        }
        xs
    };
    let mut gf = BioFeature {
        ann: CvGffNode {
            kind: g.ann.kind.clone(),
            origin: g.ann.origin.clone(),
            id: g.ann.id.clone(),
            attrs: g.ann.attrs.clone(),
            scores: Vec::new(),
            phases: Vec::new(),
            created: false,
        },
        parts: vec![BioSegment { start: g.span.0, end: g.span.1, strand: g.strand }],
        children: Vec::new(),
    };
    for t in &g.transcripts {
        let mut kids = Vec::new();
        let exons_tx = tx_order(t.exons.clone());
        if !t.ann.id.is_empty() {
            for e in &exons_tx {
                kids.push(cv_model_leaf("exon", "", &t.ann.origin, g.strand, &[*e], Vec::new()));
            }
        }
        if let Some(cds) = &t.cds {
            let cds_tx = tx_order(bio_cds_spans(&t.exons, &t.cds));
            let ph = cv_derived_phases(&cds_tx, cds.phase);
            kids.push(cv_model_leaf("CDS", &cds.ann, &t.ann.origin, g.strand, &cds_tx, ph));
            if !t.ann.id.is_empty() {
                let (f5, f3) = cv_utr_spans(&t.exons, cds.range, minus);
                for u in &f5 {
                    kids.push(cv_model_leaf("five_prime_UTR", "", &t.ann.origin, g.strand, &[*u], Vec::new()));
                }
                for u in &f3 {
                    kids.push(cv_model_leaf("three_prime_UTR", "", &t.ann.origin, g.strand, &[*u], Vec::new()));
                }
            }
        }
        if t.ann.id.is_empty() {
            gf.children.extend(kids);
            continue;
        }
        gf.children.push(BioFeature {
            ann: CvGffNode {
                kind: t.ann.kind.clone(),
                origin: t.ann.origin.clone(),
                id: t.ann.id.clone(),
                attrs: t.ann.attrs.clone(),
                scores: Vec::new(),
                phases: Vec::new(),
                created: false,
            },
            parts: vec![BioSegment { start: t.exons[0].0, end: t.exons[t.exons.len() - 1].1, strand: g.strand }],
            children: kids,
        });
    }
    BioRoot { ann: g.ann.seqid.clone(), feature: gf }
}

pub fn cv_entry_root(_bio: i64, e: &CvGffEntry) -> CvGffRoot {
    match e {
        CvGffEntry::SimpleCodingGene(g) | CvGffEntry::SimpleNonCodingGene(g) => cv_gene_root(g),
        CvGffEntry::ComplexCodingGene(_, r) | CvGffEntry::ComplexNonCodingGene(_, r) => r.clone(),
        CvGffEntry::OtherFeature(r) => r.clone(),
    }
}

// Text formats
// ============
//
// Line reading (plain or gzip), atomic writers, FASTA, FASTQ, GFF3, GTF and
// BED, as streaming readers and batch formatters.

// Sequence batches hold about this many bytes; annotation and BED batches
// this many records.
const CV_BATCH_BYTES: usize = 8 << 20;
const CV_BATCH_TREES: usize = 4096;

// Reads lines from a plain or gzip-compressed file; concatenated gzip members
// read as one stream.
pub struct CvLineReader {
    path: String,
    inner: Box<dyn std::io::BufRead + Send>,
    lineno: usize,
}

impl CvLineReader {
    pub fn open(path: &str) -> CvLineReader {
        use std::io::BufRead;
        let f = std::fs::File::open(path).unwrap_or_else(|e| panic!("cannot open {}: {}", path, e));
        let mut br = std::io::BufReader::with_capacity(1 << 18, f);
        let gz = {
            let head = br.fill_buf().unwrap_or_else(|e| panic!("read error in {}: {}", path, e));
            head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b
        };
        let inner: Box<dyn std::io::BufRead + Send> = if gz {
            Box::new(CvInflated::spawn(br))
        } else {
            Box::new(br)
        };
        CvLineReader { path: path.to_string(), inner, lineno: 0 }
    }

    // The next line, without its line ending, into `line`; false at end of file.
    pub fn next(&mut self, line: &mut Vec<u8>) -> bool {
        use std::io::BufRead;
        line.clear();
        let n = self
            .inner
            .read_until(b'\n', line)
            .unwrap_or_else(|e| panic!("read error in {}: {}", self.path, e));
        if n == 0 {
            return false;
        }
        if line.last() == Some(&b'\n') {
            line.pop();
        }
        if line.last() == Some(&b'\r') {
            line.pop();
        }
        self.lineno += 1;
        true
    }

    // "path:line: msg", for the line last returned.
    pub fn fail(&self, msg: &str) -> ! {
        panic!("{}:{}: {}", self.path, self.lineno, msg)
    }
}

// The decompressed bytes of a gzip stream (concatenated members read as
// one), inflated in blocks. An empty block marks the end, so a lost
// inflater is an error, not an end.
struct CvInflated {
    blocks: std::sync::mpsc::Receiver<std::io::Result<Vec<u8>>>,
    buf: Vec<u8>,
    pos: usize,
    done: bool,
}

const CV_INFLATE_BLOCK: usize = 1 << 20;

impl CvInflated {
    fn spawn<R: std::io::BufRead + Send + 'static>(input: R) -> CvInflated {
        use std::io::Read;
        let (tx, rx) = std::sync::mpsc::sync_channel(4);
        std::thread::spawn(move || {
            let mut d = flate2::bufread::MultiGzDecoder::new(input);
            loop {
                let mut b = vec![0u8; CV_INFLATE_BLOCK];
                let mut n = 0;
                let r = loop {
                    match d.read(&mut b[n..]) {
                        Ok(0) => break Ok(()),
                        Ok(k) => {
                            n += k;
                            if n == b.len() {
                                break Ok(());
                            }
                        }
                        Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                        Err(e) => break Err(e),
                    }
                };
                let end = n < b.len();
                b.truncate(n);
                let sent = match r {
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        return;
                    }
                    Ok(()) if n > 0 => tx.send(Ok(b)),
                    Ok(()) => Ok(()),
                };
                if sent.is_err() {
                    return;
                }
                if end {
                    let _ = tx.send(Ok(Vec::new()));
                    return;
                }
            }
        });
        CvInflated { blocks: rx, buf: Vec::new(), pos: 0, done: false }
    }
}

impl std::io::Read for CvInflated {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        use std::io::BufRead;
        let n = {
            let b = self.fill_buf()?;
            let n = b.len().min(out.len());
            out[..n].copy_from_slice(&b[..n]);
            n
        };
        self.consume(n);
        Ok(n)
    }
}

impl std::io::BufRead for CvInflated {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        while self.pos == self.buf.len() && !self.done {
            match self.blocks.recv() {
                Ok(Ok(b)) if b.is_empty() => self.done = true,
                Ok(Ok(b)) => {
                    self.buf = b;
                    self.pos = 0;
                }
                Ok(Err(e)) => {
                    self.done = true;
                    return Err(e);
                }
                Err(_) => {
                    self.done = true;
                    return Err(std::io::Error::other("the gzip inflater stopped before the end of the stream"));
                }
            }
        }
        Ok(&self.buf[self.pos..])
    }

    fn consume(&mut self, n: usize) {
        self.pos = (self.pos + n).min(self.buf.len());
    }
}

fn cv_utf8(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

fn cv_is_gz(path: &str) -> bool {
    path.ends_with(".gz")
}

// Writes a file, gzip-compressed when the path ends in ".gz". Output goes to
// "<path>.part" and is renamed to <path> by close(); dropping an unclosed
// writer removes the part file, so a write that fails part-way leaves no file
// that looks complete.
enum CvOut {
    Plain(std::io::BufWriter<std::fs::File>),
    Gz(flate2::write::GzEncoder<std::io::BufWriter<std::fs::File>>),
}

pub struct CvWriter {
    path: String,
    part: String,
    out: Option<CvOut>,
}

impl CvWriter {
    pub fn create(path: &str) -> CvWriter {
        let part = format!("{}.part", path);
        let f = std::fs::File::create(&part).unwrap_or_else(|e| panic!("cannot open {} for writing: {}", part, e));
        let buf = std::io::BufWriter::with_capacity(1 << 18, f);
        let out = if cv_is_gz(path) {
            CvOut::Gz(flate2::write::GzEncoder::new(buf, flate2::Compression::default()))
        } else {
            CvOut::Plain(buf)
        };
        CvWriter { path: path.to_string(), part, out: Some(out) }
    }

    pub fn write(&mut self, data: &[u8]) {
        use std::io::Write;
        let r = match self.out.as_mut().unwrap() {
            CvOut::Plain(w) => w.write_all(data),
            CvOut::Gz(w) => w.write_all(data),
        };
        r.unwrap_or_else(|e| panic!("write error in {}: {}", self.path, e));
    }

    pub fn close(mut self) {
        use std::io::Write;
        let r = match self.out.take().unwrap() {
            CvOut::Plain(mut w) => w.flush(),
            CvOut::Gz(w) => w.finish().and_then(|mut b| b.flush()),
        };
        r.unwrap_or_else(|e| panic!("error closing {}: {}", self.path, e));
        std::fs::rename(&self.part, &self.path)
            .unwrap_or_else(|e| panic!("cannot rename {} to {}: {}", self.part, self.path, e));
    }
}

impl Drop for CvWriter {
    fn drop(&mut self) {
        if self.out.take().is_some() {
            let _ = std::fs::remove_file(&self.part);
        }
    }
}

// Appends text to a file, as a new gzip member when the path ends in ".gz".
pub fn cv_append_text(_bio: i64, path: &String, text: &String) {
    use std::io::Write;
    let f = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
        .unwrap_or_else(|e| panic!("cannot open {} for appending: {}", path, e));
    if cv_is_gz(path) {
        let mut g = flate2::write::GzEncoder::new(f, flate2::Compression::default());
        g.write_all(text.as_bytes()).unwrap_or_else(|e| panic!("write error in {}: {}", path, e));
        g.finish().unwrap_or_else(|e| panic!("write error in {}: {}", path, e));
    } else {
        let mut f = f;
        f.write_all(text.as_bytes()).unwrap_or_else(|e| panic!("write error in {}: {}", path, e));
    }
}

// Creates an empty file, replacing any file at the path.
pub fn cv_reset_file(_bio: i64, path: &String) {
    std::fs::File::create(path).unwrap_or_else(|e| panic!("cannot create {}: {}", path, e));
}

// Collects records and hands them to a sink in batches.
struct CvBatcher<'a, T, S: Fn(&Vec<T>) -> R, R> {
    sink: &'a S,
    limit: usize,
    weight: usize,
    batch: Vec<T>,
    _r: std::marker::PhantomData<R>,
}

impl<'a, T, S: Fn(&Vec<T>) -> R, R> CvBatcher<'a, T, S, R> {
    fn new(sink: &'a S, limit: usize) -> Self {
        CvBatcher { sink, limit, weight: 0, batch: Vec::new(), _r: std::marker::PhantomData }
    }
    fn add(&mut self, x: T, w: usize) {
        self.weight += w;
        self.batch.push(x);
        if self.weight >= self.limit {
            self.flush();
        }
    }
    fn flush(&mut self) {
        if self.batch.is_empty() {
            return;
        }
        (self.sink)(&self.batch);
        self.batch.clear();
        self.weight = 0;
    }
}

fn cv_trim_ws(s: &str) -> &str {
    s.trim_matches(|c| c == ' ' || c == '\t')
}

fn cv_parse_u64(r: &CvLineReader, s: &str, what: &str) -> u64 {
    if s.is_empty() || !s.bytes().all(|c| c.is_ascii_digit()) {
        r.fail(&format!("bad {} '{}'", what, s));
    }
    match s.parse::<u64>() {
        Ok(v) => v,
        Err(_) => r.fail(&format!("{} out of range '{}'", what, s)),
    }
}

// strtod's grammar, minus hex floats: what C++'s reader accepts.
fn cv_parse_score(r: &CvLineReader, s: &str) -> Option<f64> {
    if s == "." {
        return None;
    }
    let t = s.trim_start_matches(|c: char| c.is_ascii_whitespace());
    match t.parse::<f64>() {
        Ok(v) if !s.is_empty() && (v.is_finite() || t.to_ascii_lowercase().contains("inf") || t.to_ascii_lowercase().contains("nan")) => Some(v),
        _ => r.fail(&format!("bad score '{}'", s)),
    }
}

// printf's "%.{prec}g".
fn cv_fmt_g(v: f64, prec: usize) -> String {
    if v == 0.0 {
        return if v.is_sign_negative() { "-0".to_string() } else { "0".to_string() };
    }
    if !v.is_finite() {
        return if v.is_nan() { "nan".to_string() } else if v > 0.0 { "inf".to_string() } else { "-inf".to_string() };
    }
    let p = prec.max(1);
    let e = format!("{:.*e}", p - 1, v);
    let (mant, exp) = e.split_at(e.find('e').unwrap());
    let x: i64 = exp[1..].parse().unwrap();
    let strip = |s: String| -> String {
        if s.contains('.') {
            let t = s.trim_end_matches('0');
            t.trim_end_matches('.').to_string()
        } else {
            s
        }
    };
    if (x as i64) < (p as i64) && x >= -4 {
        let decimals = (p as i64 - 1 - x).max(0) as usize;
        strip(format!("{:.*}", decimals, v))
    } else {
        let m = strip(mant.to_string());
        let sign = if x < 0 { '-' } else { '+' };
        format!("{}e{}{:02}", m, sign, x.abs())
    }
}

// An integral value as an integer, else the shortest decimal text that
// reads back as the same double.
fn cv_format_score(v: Option<f64>) -> String {
    let v = match v {
        None => return ".".to_string(),
        Some(v) => v,
    };
    if v.is_finite() && v.abs() < 1e15 && v == (v as i64) as f64 {
        return (v as i64).to_string();
    }
    let mut s = String::new();
    for prec in 1..=17 {
        s = cv_fmt_g(v, prec);
        if s.parse::<f64>().map(|x| x == v).unwrap_or(false) {
            break;
        }
    }
    s
}

fn cv_parse_strand(r: &CvLineReader, s: &str) -> BioStrand {
    match s {
        "+" => BioStrand::Plus,
        "-" => BioStrand::Minus,
        "." => BioStrand::Unstranded,
        "?" => BioStrand::Unknown,
        _ => r.fail(&format!("bad strand '{}'", s)),
    }
}

fn cv_strand_char(s: BioStrand) -> char {
    match s {
        BioStrand::Plus => '+',
        BioStrand::Minus => '-',
        BioStrand::Unstranded => '.',
        BioStrand::Unknown => '?',
    }
}


// FASTA
// -----

// Whether a line holds a space or a tab. Blocks of 32 bytes are tested
// whole, without an early exit, so the test compiles to vector compares.
fn cv_has_blank(b: &[u8]) -> bool {
    let mut blocks = b.chunks_exact(32);
    for c in &mut blocks {
        let mut hit = 0u8;
        for &x in c {
            hit |= (x == b' ') as u8 | (x == b'\t') as u8;
        }
        if hit != 0 {
            return true;
        }
    }
    blocks.remainder().iter().any(|&x| x == b' ' || x == b'\t')
}

pub fn cv_stream_fasta<S: Fn(&Vec<BioNamedSeq>) -> R, R>(_bio: i64, path: &String, sink: S) {
    let mut r = CvLineReader::open(path);
    let mut out = CvBatcher::new(&sink, CV_BATCH_BYTES);
    let mut line = Vec::new();
    let mut cur: Option<BioNamedSeq> = None;
    while r.next(&mut line) {
        if line.is_empty() || line[0] == b';' {
            continue;
        }
        if line[0] == b'>' {
            if let Some(e) = cur.take() {
                let w = e.ann.len() + e.bases.len();
                out.add(e, w);
            }
            cur = Some(BioSequence { ann: cv_utf8(&line[1..]), bases: Vec::new() });
            continue;
        }
        match cur.as_mut() {
            None => r.fail("sequence before the first '>' header"),
            Some(e) => {
                if cv_has_blank(&line) {
                    e.bases.extend(line.iter().filter(|&&c| c != b' ' && c != b'\t'));
                } else {
                    e.bases.extend_from_slice(&line);
                }
            }
        }
    }
    if let Some(e) = cur.take() {
        let w = e.ann.len() + e.bases.len();
        out.add(e, w);
    }
    out.flush();
}

const CV_FASTA_WIDTH: usize = 60;

fn cv_fasta_text(s: &mut Vec<u8>, e: &BioNamedSeq) {
    s.push(b'>');
    s.extend_from_slice(e.ann.as_bytes());
    s.push(b'\n');
    for chunk in e.bases.chunks(CV_FASTA_WIDTH) {
        s.extend_from_slice(chunk);
        s.push(b'\n');
    }
}

fn cv_bytes_string(v: Vec<u8>) -> String {
    String::from_utf8(v).unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned())
}

pub fn cv_format_fasta(_bio: i64, batch: &Vec<BioNamedSeq>) -> String {
    let mut s = Vec::new();
    for e in batch {
        cv_fasta_text(&mut s, e);
    }
    cv_bytes_string(s)
}


// FASTQ
// -----

// The next four-line record, or None at a clean end of file.
fn cv_next_fastq(r: &mut CvLineReader, h: &mut Vec<u8>, s: &mut Vec<u8>, p: &mut Vec<u8>, q: &mut Vec<u8>) -> Option<BioSeqRead> {
    loop {
        if !r.next(h) {
            return None;
        }
        if !h.is_empty() {
            break;
        }
    }
    if h[0] != b'@' {
        r.fail("expected a FASTQ header starting with '@'");
    }
    if !r.next(s) {
        r.fail("truncated FASTQ record");
    }
    if !r.next(p) || p.is_empty() || p[0] != b'+' {
        r.fail("expected a '+' line");
    }
    if !r.next(q) {
        r.fail("truncated FASTQ record");
    }
    if q.len() != s.len() {
        r.fail("quality length differs from sequence length");
    }
    Some(BioSequence { ann: cv_utf8(&h[1..]), bases: BioBaseQual { bases: std::mem::take(s), quals: std::mem::take(q) } })
}

fn cv_fastq_text(s: &mut Vec<u8>, e: &BioSeqRead) {
    if e.bases.bases.len() != e.bases.quals.len() {
        panic!("FASTQ entry '{}': quality length differs from sequence length", e.ann);
    }
    s.push(b'@');
    s.extend_from_slice(e.ann.as_bytes());
    s.push(b'\n');
    s.extend_from_slice(&e.bases.bases);
    s.extend_from_slice(b"\n+\n");
    s.extend_from_slice(&e.bases.quals);
    s.push(b'\n');
}

pub fn cv_format_fastq(_bio: i64, batch: &Vec<BioSeqRead>) -> String {
    let mut s = Vec::new();
    for e in batch {
        cv_fastq_text(&mut s, e);
    }
    cv_bytes_string(s)
}

pub fn cv_stream_fastq<S: Fn(&Vec<BioSeqRead>) -> R, R>(_bio: i64, path: &String, sink: S) {
    let mut r = CvLineReader::open(path);
    let mut out = CvBatcher::new(&sink, CV_BATCH_BYTES);
    let (mut h, mut s, mut p, mut q) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    while let Some(e) = cv_next_fastq(&mut r, &mut h, &mut s, &mut p, &mut q) {
        let w = e.ann.len() + 2 * e.bases.bases.len();
        out.add(e, w);
    }
    out.flush();
}

pub fn cv_stream_fastq_pairs<S: Fn(&Vec<(BioSeqRead, BioSeqRead)>) -> R, R>(_bio: i64, path1: &String, path2: &String, sink: S) {
    let mut r1 = CvLineReader::open(path1);
    let mut r2 = CvLineReader::open(path2);
    let mut out = CvBatcher::new(&sink, CV_BATCH_BYTES);
    let (mut h, mut s, mut p, mut q) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    loop {
        let a = cv_next_fastq(&mut r1, &mut h, &mut s, &mut p, &mut q);
        let b = cv_next_fastq(&mut r2, &mut h, &mut s, &mut p, &mut q);
        match (a, b) {
            (None, None) => break,
            (Some(a), Some(b)) => {
                let w = a.ann.len() + b.ann.len() + 2 * (a.bases.bases.len() + b.bases.bases.len());
                out.add((a, b), w);
            }
            _ => panic!("mate files {} and {} hold different numbers of reads", path1, path2),
        }
    }
    out.flush();
}


// GFF3 and GTF
// ------------

type CvAttrs = Vec<(String, Vec<String>)>;

fn cv_attr_add(attrs: &mut CvAttrs, key: String, values: Vec<String>) {
    for (k, vs) in attrs.iter_mut() {
        if *k == key {
            vs.extend(values);
            return;
        }
    }
    attrs.push((key, values));
}

fn cv_attr_get<'a>(attrs: &'a CvAttrs, key: &str) -> Option<&'a Vec<String>> {
    attrs.iter().find(|(k, _)| k == key).map(|(_, v)| v)
}

fn cv_hex(c: u8) -> Option<u8> {
    match c {
        b'0'..=b'9' => Some(c - b'0'),
        b'a'..=b'f' => Some(c - b'a' + 10),
        b'A'..=b'F' => Some(c - b'A' + 10),
        _ => None,
    }
}

fn cv_percent_decode_with<F: Fn(&str) -> String>(s: &str, fail: F) -> String {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] != b'%' {
            out.push(b[i]);
            i += 1;
            continue;
        }
        if i + 2 >= b.len() {
            panic!("{}", fail(&format!("truncated percent escape in '{}'", s)));
        }
        match (cv_hex(b[i + 1]), cv_hex(b[i + 2])) {
            (Some(hi), Some(lo)) => out.push(hi * 16 + lo),
            _ => panic!("{}", fail(&format!("bad percent escape in '{}'", s))),
        }
        i += 3;
    }
    cv_bytes_string(out)
}

fn cv_reader_msg(r: &CvLineReader, m: &str) -> String {
    format!("{}:{}: {}", r.path, r.lineno, m)
}

fn cv_percent_encode(s: &str) -> String {
    const HEX: &[u8] = b"0123456789ABCDEF";
    let mut out = Vec::with_capacity(s.len());
    for &c in s.as_bytes() {
        if c < 0x20 || c == 0x7f || c == b'%' || c == b';' || c == b'=' || c == b'&' || c == b',' {
            out.push(b'%');
            out.push(HEX[(c >> 4) as usize]);
            out.push(HEX[(c & 15) as usize]);
        } else {
            out.push(c);
        }
    }
    cv_bytes_string(out)
}

fn cv_attrs_parse(col: &str) -> CvAttrs {
    let fail = |m: &str| format!("attributes: {}", m);
    let mut attrs = CvAttrs::new();
    if col.is_empty() || col == "." {
        return attrs;
    }
    for field in col.split(';') {
        let f = cv_trim_ws(field);
        if f.is_empty() {
            continue;
        }
        let eq = match f.find('=') {
            Some(eq) => eq,
            None => panic!("{}", fail(&format!("attribute without '=': '{}'", f))),
        };
        let values = f[eq + 1..].split(',').map(|v| cv_percent_decode_with(v, fail)).collect();
        cv_attr_add(&mut attrs, cv_percent_decode_with(&f[..eq], fail), values);
    }
    attrs
}

fn cv_attrs_text(attrs: &CvAttrs) -> String {
    let mut s = String::new();
    for (k, vs) in attrs {
        if !s.is_empty() {
            s.push(';');
        }
        s.push_str(&cv_percent_encode(k));
        s.push('=');
        for (i, v) in vs.iter().enumerate() {
            if i > 0 {
                s.push(',');
            }
            s.push_str(&cv_percent_encode(v));
        }
    }
    s
}

pub fn cv_attr_values(_bio: i64, key: &String, attrs: &String) -> Vec<String> {
    cv_attr_get(&cv_attrs_parse(attrs), key).cloned().unwrap_or_default()
}

// Splits a GFF3 attribute column into its ID, its Parents and the rest of
// the column, which is kept as written. Escapes are checked everywhere.
fn cv_split_gff3_attrs(r: &CvLineReader, col: &str, id: &mut String, parents: &mut Vec<String>) -> String {
    let mut rest = String::new();
    if col == "." {
        return rest;
    }
    let fail = |m: &str| cv_reader_msg(r, m);
    let mut have_id = false;
    for field in col.split(';') {
        let f = cv_trim_ws(field);
        if f.is_empty() {
            continue;
        }
        let eq = match f.find('=') {
            Some(eq) => eq,
            None => r.fail(&format!("attribute without '=': '{}'", f)),
        };
        let key = cv_percent_decode_with(&f[..eq], fail);
        let values: Vec<String> = f[eq + 1..].split(',').map(|v| cv_percent_decode_with(v, fail)).collect();
        if key == "ID" {
            if have_id || values.len() != 1 {
                r.fail("attribute ID has several values");
            }
            *id = values[0].clone();
            have_id = true;
        } else if key == "Parent" {
            parents.extend(values);
        } else {
            if !rest.is_empty() {
                rest.push(';');
            }
            rest.push_str(f);
        }
    }
    rest
}

// GTF attributes: `key "value"; key value;`, a key repeated for several
// values.
fn cv_parse_gtf_attrs(r: &CvLineReader, col: &str) -> CvAttrs {
    let mut attrs = CvAttrs::new();
    let b = col.as_bytes();
    let n = b.len();
    let mut i = 0;
    let skip = |i: &mut usize| {
        while *i < n && (b[*i] == b' ' || b[*i] == b'\t') {
            *i += 1;
        }
    };
    loop {
        skip(&mut i);
        while i < n && b[i] == b';' {
            i += 1;
            skip(&mut i);
        }
        if i >= n {
            break;
        }
        let k0 = i;
        while i < n && b[i] != b' ' && b[i] != b'\t' && b[i] != b';' {
            i += 1;
        }
        let key = col[k0..i].to_string();
        skip(&mut i);
        let value;
        if i < n && b[i] == b'"' {
            let close = match col[i + 1..].find('"') {
                Some(c) => i + 1 + c,
                None => r.fail("unterminated quote in attributes"),
            };
            value = col[i + 1..close].to_string();
            i = close + 1;
        } else {
            let v0 = i;
            while i < n && b[i] != b';' {
                i += 1;
            }
            value = cv_trim_ws(&col[v0..i]).to_string();
        }
        if key.is_empty() {
            r.fail("attribute without a key");
        }
        cv_attr_add(&mut attrs, key.clone(), vec![value]);
        skip(&mut i);
        if i < n && b[i] != b';' {
            r.fail(&format!("expected ';' after attribute {}", key));
        }
    }
    attrs
}

fn cv_phase_char(p: BioPhase) -> char {
    match p {
        BioPhase::Phase0 => '0',
        BioPhase::Phase1 => '1',
        BioPhase::Phase2 => '2',
        BioPhase::PhaseNone => '.',
    }
}

struct CvGffLine {
    seqid: String,
    origin: String,
    kind: String,
    part: BioSegment,
    score: Option<f64>,
    phase: BioPhase,
}

fn cv_parse_gff_columns(r: &CvLineReader, line: &str) -> (CvGffLine, String) {
    let cols: Vec<&str> = line.split('\t').collect();
    if cols.len() != 9 {
        r.fail(&format!("expected 9 tab-separated columns, found {}", cols.len()));
    }
    let start = cv_parse_u64(r, cols[3], "start");
    let end = cv_parse_u64(r, cols[4], "end");
    if start == 0 {
        r.fail("start is 0; GFF coordinates are 1-based");
    }
    if start > end + 1 {
        r.fail("start is past end");
    }
    let part = BioSegment { start: start - 1, end, strand: cv_parse_strand(r, cols[6]) };
    let score = cv_parse_score(r, cols[5]);
    let phase = match cols[7] {
        "." => BioPhase::PhaseNone,
        "0" => BioPhase::Phase0,
        "1" => BioPhase::Phase1,
        "2" => BioPhase::Phase2,
        x => r.fail(&format!("bad phase '{}'", x)),
    };
    (
        CvGffLine {
            seqid: cols[0].to_string(),
            origin: if cols[1] == "." { String::new() } else { cols[1].to_string() },
            kind: cols[2].to_string(),
            part,
            score,
            phase,
        },
        cols[8].to_string(),
    )
}

// A node under construction: the node, one segment, score and phase per
// line, and where it sits.
#[derive(Clone)]
struct CvGffBuild {
    seqid: String,
    ann: CvGffNode,
    parts: Vec<BioSegment>,
    parents: Vec<String>,
    children: Vec<usize>,
}

fn cv_built(b: &CvGffBuild) -> BioFeature<CvGffNode> {
    cv_built_feature(&b.ann, &b.parts)
}

// Builds the trees of a set of nodes whose Parent references resolve among
// themselves, in order of first appearance, copying a node under each of its
// parents.
fn cv_gff_trees(
    path: &str,
    nodes: &mut Vec<CvGffBuild>,
    by_id: &std::collections::HashMap<String, usize>,
    roots: &mut Vec<CvGffRoot>,
) {
    let mut tops = Vec::new();
    for i in 0..nodes.len() {
        if nodes[i].parents.is_empty() {
            tops.push(i);
            continue;
        }
        for p in nodes[i].parents.clone() {
            let j = match by_id.get(&p) {
                Some(&j) => j,
                None => panic!("{}: Parent '{}' of a {} feature is not defined", path, p, nodes[i].ann.kind),
            };
            if nodes[j].seqid != nodes[i].seqid {
                panic!("{}: feature tree '{}' spans several sequences", path, p);
            }
            nodes[j].children.push(i);
        }
    }
    let mut state = vec![0u8; nodes.len()];
    fn build(path: &str, nodes: &Vec<CvGffBuild>, state: &mut Vec<u8>, i: usize) -> BioFeature<CvGffNode> {
        if state[i] == 1 {
            panic!("{}: Parent references form a cycle", path);
        }
        state[i] = 1;
        let mut f = cv_built(&nodes[i]);
        for &c in &nodes[i].children {
            f.children.push(build(path, nodes, state, c));
        }
        state[i] = 2;
        f
    }
    for &t in &tops {
        let f = build(path, nodes, &mut state, t);
        roots.push(BioRoot { ann: nodes[t].seqid.clone(), feature: f });
    }
    if state.iter().any(|&s| s == 0) {
        panic!("{}: Parent references form a cycle", path);
    }
}

// Reads GFF3. Trees are complete at a "###" line or at the end of the file;
// a file without "###" lines is held in memory until its end.
pub fn cv_stream_gff3<S: Fn(&Vec<CvGffRoot>) -> R, R>(_bio: i64, path: &String, sink: S) {
    let mut r = CvLineReader::open(path);
    let mut out = CvBatcher::new(&sink, CV_BATCH_TREES);
    let mut nodes: Vec<CvGffBuild> = Vec::new();
    let mut by_id: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    let flush = |nodes: &mut Vec<CvGffBuild>, by_id: &mut std::collections::HashMap<String, usize>, out: &mut CvBatcher<CvGffRoot, S, R>| {
        let mut roots = Vec::new();
        cv_gff_trees(path, nodes, by_id, &mut roots);
        for root in roots {
            out.add(root, 1);
        }
        nodes.clear();
        by_id.clear();
    };
    let mut raw = Vec::new();
    while r.next(&mut raw) {
        if raw.is_empty() {
            continue;
        }
        let line = cv_utf8(&raw);
        if line.starts_with('#') {
            if line == "###" {
                flush(&mut nodes, &mut by_id, &mut out);
            }
            if line.starts_with("##FASTA") {
                break;
            }
            continue;
        }
        let (g, attr_col) = cv_parse_gff_columns(&r, &line);
        let mut id = String::new();
        let mut parents = Vec::new();
        let attrs = cv_split_gff3_attrs(&r, &attr_col, &mut id, &mut parents);
        if !id.is_empty() {
            if let Some(&j) = by_id.get(&id) {
                let b = &mut nodes[j];
                if b.seqid != g.seqid || b.ann.kind != g.kind {
                    r.fail(&format!("ID '{}' is reused by a different feature", id));
                }
                b.parts.push(g.part);
                b.ann.scores.push(g.score);
                b.ann.phases.push(g.phase);
                continue;
            }
            by_id.insert(id.clone(), nodes.len());
        }
        nodes.push(CvGffBuild {
            seqid: g.seqid,
            ann: CvGffNode {
                kind: g.kind,
                origin: g.origin,
                id,
                attrs,
                scores: vec![g.score],
                phases: vec![g.phase],
                created: false,
            },
            parts: vec![g.part],
            parents,
            children: Vec::new(),
        });
    }
    flush(&mut nodes, &mut by_id, &mut out);
    out.flush();
}

fn cv_check_parallel(n: &CvGffNode, nparts: usize) {
    if (!n.scores.is_empty() && n.scores.len() != nparts) || (!n.phases.is_empty() && n.phases.len() != nparts) {
        panic!("a {} node's scores and phases do not match its parts", n.kind);
    }
}

fn cv_node_score(n: &CvGffNode, i: usize) -> String {
    if n.scores.is_empty() { ".".to_string() } else { cv_format_score(n.scores[i]) }
}

fn cv_node_phase(n: &CvGffNode, i: usize) -> char {
    if n.phases.is_empty() { '.' } else { cv_phase_char(n.phases[i]) }
}

fn cv_feature_line(s: &mut String, seqid: &str, n: &CvGffNode, p: &BioSegment, i: usize, attrs: &str) {
    use std::fmt::Write;
    let origin = if n.origin.is_empty() { "." } else { &n.origin };
    let _ = write!(
        s,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        seqid,
        origin,
        n.kind,
        p.start + 1,
        p.end,
        cv_node_score(n, i),
        cv_strand_char(p.strand),
        cv_node_phase(n, i),
        attrs
    );
}

// One tree as GFF3 lines, followed by "###". A node copied under several
// parents is written once, listing all of them. A node without an ID that
// has children gets `prefix` followed by a count kept in `fresh`.
fn cv_gff3_text(s: &mut String, root: &CvGffRoot, prefix: &str, fresh: &mut usize) {
    let mut parents_of: std::collections::HashMap<String, Vec<String>> = std::collections::HashMap::new();
    // (feature, key): key is the node's id, or "\x01" + its parent for a
    // leaf without an id.
    let mut order: Vec<(&BioFeature<CvGffNode>, String)> = Vec::new();
    fn visit<'a>(
        f: &'a BioFeature<CvGffNode>,
        parent: Option<&str>,
        prefix: &str,
        fresh: &mut usize,
        parents_of: &mut std::collections::HashMap<String, Vec<String>>,
        order: &mut Vec<(&'a BioFeature<CvGffNode>, String)>,
    ) {
        let mut id = f.ann.id.clone();
        if id.is_empty() && !f.children.is_empty() {
            *fresh += 1;
            id = format!("{}{}", prefix, fresh);
        }
        let seen = !id.is_empty() && parents_of.contains_key(&id);
        if !id.is_empty() {
            let ps = parents_of.entry(id.clone()).or_default();
            if let Some(p) = parent {
                ps.push(p.to_string());
            }
        }
        if !seen {
            order.push((f, id.clone()));
        }
        if id.is_empty() {
            if let Some(p) = parent {
                order.last_mut().unwrap().1 = format!("\x01{}", p);
            }
        }
        if !seen {
            for c in &f.children {
                visit(c, if id.is_empty() { None } else { Some(&id) }, prefix, fresh, parents_of, order);
            }
        }
    }
    visit(&root.feature, None, prefix, fresh, &mut parents_of, &mut order);
    for (f, key) in &order {
        let n = &f.ann;
        cv_check_parallel(n, f.parts.len());
        let mut attrs = String::new();
        let mut append = |a: &str| {
            if a.is_empty() {
                return;
            }
            if !attrs.is_empty() {
                attrs.push(';');
            }
            attrs.push_str(a);
        };
        if let Some(p) = key.strip_prefix('\x01') {
            append(&format!("Parent={}", cv_percent_encode(p)));
        } else if !key.is_empty() {
            append(&format!("ID={}", cv_percent_encode(key)));
            let ps = &parents_of[key];
            if !ps.is_empty() {
                let enc: Vec<String> = ps.iter().map(|p| cv_percent_encode(p)).collect();
                append(&format!("Parent={}", enc.join(",")));
            }
        }
        append(&n.attrs);
        if attrs.is_empty() {
            attrs = ".".to_string();
        }
        for (i, p) in f.parts.iter().enumerate() {
            cv_feature_line(s, &root.ann, n, p, i, &attrs);
        }
    }
    s.push_str("###\n");
}

pub fn cv_format_gff3(_bio: i64, offset: i64, batch: &Vec<CvGffRoot>) -> String {
    let mut s = if offset == 0 { "##gff-version 3\n".to_string() } else { String::new() };
    let prefix = format!("bio_node_{}_", offset);
    let mut fresh = 0usize;
    for root in batch {
        cv_gff3_text(&mut s, root, &prefix, &mut fresh);
    }
    s
}

// A gene assembled from GTF lines.
#[derive(Default)]
struct CvGtfGene {
    seqid: String,
    gene: Option<CvGffBuild>,
    tx_order: Vec<String>,
    tx: std::collections::HashMap<String, CvGffBuild>,
    tx_kids: std::collections::HashMap<String, Vec<CvGffBuild>>,
    gene_kids: Vec<CvGffBuild>,
}

// The span covering a set of parts: strand shared by all, else Unknown.
fn cv_envelope(parts: &[BioSegment]) -> BioSegment {
    let s = parts.iter().map(|p| p.start).min().unwrap_or(0);
    let e = parts.iter().map(|p| p.end).max().unwrap_or(0);
    let mut st = if parts.is_empty() { BioStrand::Unknown } else { parts[0].strand };
    if parts.iter().any(|p| p.strand != st) {
        st = BioStrand::Unknown;
    }
    BioSegment { start: s, end: e, strand: st }
}

fn cv_created(kind: &str, id: &str, attrs: &CvAttrs, origin: &str, parts: &[BioSegment]) -> BioFeature<CvGffNode> {
    let n = CvGffNode {
        kind: kind.to_string(),
        origin: origin.to_string(),
        id: id.to_string(),
        attrs: cv_attrs_text(attrs),
        scores: Vec::new(),
        phases: Vec::new(),
        created: true,
    };
    bio_feature(n, &[cv_envelope(parts)])
}

fn cv_gtf_tree(gene_id: &str, g: &CvGtfGene) -> CvGffRoot {
    let mut gene_parts = Vec::new();
    let mut origin = String::new();
    let mut txs = Vec::new();
    let empty = Vec::new();
    for t in &g.tx_order {
        let kids = g.tx_kids.get(t).unwrap_or(&empty);
        let mut tx_parts = Vec::new();
        for k in kids {
            tx_parts.extend_from_slice(&k.parts);
            if origin.is_empty() {
                origin = k.ann.origin.clone();
            }
        }
        let mut tf = match g.tx.get(t) {
            Some(b) => {
                if origin.is_empty() {
                    origin = b.ann.origin.clone();
                }
                cv_built(b)
            }
            None => {
                let a: CvAttrs = vec![
                    ("gene_id".to_string(), vec![gene_id.to_string()]),
                    ("transcript_id".to_string(), vec![t.clone()]),
                ];
                let o = if kids.is_empty() { String::new() } else { kids[0].ann.origin.clone() };
                cv_created("transcript", t, &a, &o, &tx_parts)
            }
        };
        for k in kids {
            tf.children.push(cv_built(k));
        }
        gene_parts.extend_from_slice(&tf.parts);
        txs.push(tf);
    }
    for k in &g.gene_kids {
        gene_parts.extend_from_slice(&k.parts);
        if origin.is_empty() {
            origin = k.ann.origin.clone();
        }
    }
    let mut gf = match &g.gene {
        Some(b) => cv_built(b),
        None => {
            let a: CvAttrs = vec![("gene_id".to_string(), vec![gene_id.to_string()])];
            cv_created("gene", gene_id, &a, &origin, &gene_parts)
        }
    };
    gf.children.extend(txs);
    for k in &g.gene_kids {
        gf.children.push(cv_built(k));
    }
    BioRoot { ann: g.seqid.clone(), feature: gf }
}


// Reads GTF. A gene's lines must be contiguous; a gene_id that reappears
// after another gene has started is an error.
pub fn cv_stream_gtf<S: Fn(&Vec<CvGffRoot>) -> R, R>(_bio: i64, path: &String, sink: S) {
    cv_stream_gtf_with(path, |_: &str, _: &CvAttrs| true, sink)
}

// A GTF stream keeping only lines on the named sequences and, when
// `check_tx` holds, with a non-empty transcript_id (nf-core's gtffilter).
pub fn cv_stream_gtf_filtered<S: Fn(&Vec<CvGffRoot>) -> R, R>(_bio: i64, names: &Vec<String>, check_tx: bool, path: &String, sink: S) {
    let keep: std::collections::HashSet<&str> = names.iter().map(|s| s.as_str()).collect();
    cv_stream_gtf_with(
        path,
        |seqid: &str, attrs: &CvAttrs| {
            keep.contains(seqid)
                && (!check_tx || cv_attr_get(attrs, "transcript_id").map_or(false, |v| v.iter().any(|t| !t.is_empty())))
        },
        sink,
    )
}

fn cv_stream_gtf_with<K: Fn(&str, &CvAttrs) -> bool, S: Fn(&Vec<CvGffRoot>) -> R, R>(path: &String, keep: K, sink: S) {
    let r = std::cell::RefCell::new(CvLineReader::open(path));
    let mut raw = Vec::new();
    let lines = std::iter::from_fn(|| loop {
        let mut rr = r.borrow_mut();
        if !rr.next(&mut raw) {
            return None;
        }
        if raw.is_empty() || raw[0] == b'#' {
            continue;
        }
        let line = cv_utf8(&raw);
        let (g, attr_col) = cv_parse_gff_columns(&rr, &line);
        let attrs = cv_parse_gtf_attrs(&rr, &attr_col);
        if keep(&g.seqid, &attrs) {
            return Some((g, attrs));
        }
    });
    cv_gtf_build(lines, |m: &str| cv_reader_msg(&r.borrow(), m), sink)
}

// Builds a GTF's trees from its lines. A gene's lines must be contiguous on
// one sequence; a sequence's genes are held until the sequence ends, so a
// GTF sorted by position, whose genes interleave, reads like one grouped by
// gene. `msg` places an error message.
fn cv_gtf_build<I, M, S, R>(lines: I, msg: M, sink: S)
where
    I: Iterator<Item = (CvGffLine, CvAttrs)>,
    M: Fn(&str) -> String,
    S: Fn(&Vec<CvGffRoot>) -> R,
{
    let fail = |m: &str| -> ! { panic!("{}", msg(m)) };
    let one = |attrs: &CvAttrs, key: &str| -> Option<String> {
        match cv_attr_get(attrs, key) {
            None => None,
            Some(vs) if vs.is_empty() => None,
            Some(vs) if vs.len() > 1 => fail(&format!("attribute {} has several values", key)),
            Some(vs) => Some(vs[0].clone()),
        }
    };
    let mut out = CvBatcher::new(&sink, CV_BATCH_TREES);
    let mut done: std::collections::HashSet<String> = std::collections::HashSet::new();
    let mut pending: Vec<(String, CvGtfGene)> = Vec::new();
    let mut slot: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    let mut cur_seq: Option<String> = None;
    let flush = |pending: &mut Vec<(String, CvGtfGene)>,
                 slot: &mut std::collections::HashMap<String, usize>,
                 done: &mut std::collections::HashSet<String>,
                 out: &mut CvBatcher<CvGffRoot, S, R>| {
        for (id, gene) in pending.drain(..) {
            out.add(cv_gtf_tree(&id, &gene), 1);
            done.insert(id);
        }
        slot.clear();
    };
    for (g, attrs) in lines {
        let gene_id = one(&attrs, "gene_id");
        let tx_id = one(&attrs, "transcript_id");
        let gene_id = match gene_id {
            Some(x) if !x.is_empty() => x,
            _ => fail("GTF line without a gene_id"),
        };
        if cur_seq.as_deref() != Some(g.seqid.as_str()) {
            if slot.contains_key(&gene_id) {
                fail(&format!("gene {} spans several sequences", gene_id));
            }
            flush(&mut pending, &mut slot, &mut done, &mut out);
            cur_seq = Some(g.seqid.clone());
        }
        let k = match slot.get(&gene_id) {
            Some(&k) => k,
            None => {
                if done.contains(&gene_id) {
                    fail(&format!("lines of gene {} are not contiguous", gene_id));
                }
                pending.push((gene_id.clone(), CvGtfGene { seqid: g.seqid.clone(), ..Default::default() }));
                slot.insert(gene_id.clone(), pending.len() - 1);
                pending.len() - 1
            }
        };
        let c = &mut pending[k].1;
        let is_gene = g.kind == "gene";
        let is_tx = g.kind == "transcript";
        let mut id = String::new();
        if is_gene {
            id = gene_id.clone();
        }
        if is_tx {
            if let Some(t) = &tx_id {
                id = t.clone();
            }
        }
        let b = CvGffBuild {
            seqid: g.seqid.clone(),
            ann: CvGffNode {
                kind: g.kind.clone(),
                origin: g.origin.clone(),
                id,
                attrs: cv_attrs_text(&attrs),
                scores: vec![g.score],
                phases: vec![g.phase],
                created: false,
            },
            parts: vec![g.part],
            parents: Vec::new(),
            children: Vec::new(),
        };
        match &tx_id {
            _ if is_gene => {
                if c.gene.is_some() {
                    fail(&format!("gene {} has two gene lines", gene_id));
                }
                c.gene = Some(b);
            }
            Some(t) if is_tx && !t.is_empty() => {
                if c.tx.contains_key(t) {
                    fail(&format!("transcript {} has two transcript lines", t));
                }
                if !c.tx_kids.contains_key(t) {
                    c.tx_order.push(t.clone());
                }
                c.tx_kids.entry(t.clone()).or_default();
                c.tx.insert(t.clone(), b);
            }
            Some(t) if !t.is_empty() => {
                if !c.tx_kids.contains_key(t) {
                    c.tx_order.push(t.clone());
                }
                c.tx_kids.entry(t.clone()).or_default().push(b);
            }
            _ => c.gene_kids.push(b),
        }
    }
    flush(&mut pending, &mut slot, &mut done, &mut out);
    out.flush();
}

fn cv_gtf_attrs(attrs: &CvAttrs) -> String {
    let mut s = String::new();
    for (k, vs) in attrs {
        for v in vs {
            if !s.is_empty() {
                s.push(' ');
            }
            s.push_str(k);
            s.push_str(" \"");
            s.push_str(v);
            s.push_str("\";");
        }
    }
    s
}

// Writes GTF. Nodes the reader created are not written. A line's gene_id is
// its own gene_id attribute or its root's, and its transcript_id is its own
// transcript_id attribute or that of the root's child it lies under (for
// either, the node's id stands in for a missing attribute).
fn cv_gtf_text(s: &mut String, root: &CvGffRoot) {
    fn visit(s: &mut String, seqid: &str, f: &BioFeature<CvGffNode>, depth: usize, gene_id: Option<String>, tx_id: Option<String>) {
        let n = &f.ann;
        let nattrs = cv_attrs_parse(&n.attrs);
        let nid = if n.id.is_empty() { None } else { Some(n.id.clone()) };
        let mut g = gene_id;
        let mut t = tx_id;
        match cv_attr_get(&nattrs, "gene_id") {
            Some(v) if !v.is_empty() => g = Some(v[0].clone()),
            _ if depth == 0 => g = nid.clone(),
            _ => {}
        }
        match cv_attr_get(&nattrs, "transcript_id") {
            Some(v) if !v.is_empty() => t = Some(v[0].clone()),
            _ if depth == 1 => t = nid.clone(),
            _ => {}
        }
        if !n.created {
            let gid = match &g {
                Some(x) => x.clone(),
                None => panic!("cannot write a {} feature to GTF without a gene_id", n.kind),
            };
            cv_check_parallel(n, f.parts.len());
            let mut a: CvAttrs = vec![("gene_id".to_string(), vec![gid])];
            if let Some(tt) = &t {
                if depth > 0 {
                    a.push(("transcript_id".to_string(), vec![tt.clone()]));
                }
            }
            for kv in &nattrs {
                if kv.0 != "gene_id" && kv.0 != "transcript_id" {
                    a.push(kv.clone());
                }
            }
            let attrs = cv_gtf_attrs(&a);
            for (i, p) in f.parts.iter().enumerate() {
                cv_feature_line(s, seqid, n, p, i, &attrs);
            }
        }
        for c in &f.children {
            visit(s, seqid, c, depth + 1, g.clone(), t.clone());
        }
    }
    visit(s, &root.ann, &root.feature, 0, None, None);
}

pub fn cv_format_gtf(_bio: i64, batch: &Vec<CvGffRoot>) -> String {
    let mut s = String::new();
    for root in batch {
        cv_gtf_text(&mut s, root);
    }
    s
}


// BED
// ---

fn cv_parse_bed_score(r: &CvLineReader, s: &str) -> f64 {
    if s == "." { f64::NAN } else { cv_parse_score(r, s).unwrap() }
}

fn cv_format_bed_score(v: f64) -> String {
    if v.is_nan() { ".".to_string() } else { cv_format_score(Some(v)) }
}

fn cv_parse_rgb(r: &CvLineReader, s: &str) -> (bool, u8, u8, u8) {
    if s == "0" {
        return (false, 0, 0, 0);
    }
    let xs: Vec<&str> = s.split(',').collect();
    if xs.len() != 3 {
        r.fail(&format!("bad itemRgb '{}'", s));
    }
    let mut c = [0u8; 3];
    for i in 0..3 {
        let v = cv_parse_u64(r, xs[i], "itemRgb");
        if v > 255 {
            r.fail(&format!("bad itemRgb '{}'", s));
        }
        c[i] = v as u8;
    }
    (true, c[0], c[1], c[2])
}

fn cv_format_rgb(c: &(bool, u8, u8, u8)) -> String {
    if !c.0 { "0".to_string() } else { format!("{},{},{}", c.1, c.2, c.3) }
}

fn cv_bed_columns<'a>(r: &CvLineReader, line: &'a str, n: usize) -> Vec<&'a str> {
    let cols: Vec<&str> = line.splitn(n + 1, '\t').take(n).collect();
    if cols.len() < n {
        r.fail(&format!("expected at least {} tab-separated columns", n));
    }
    cols
}

fn cv_bed_skip(line: &str) -> bool {
    line.is_empty() || line.starts_with('#') || line.starts_with("track") || line.starts_with("browser")
}

fn cv_bed3_of(r: &CvLineReader, cols: &[&str]) -> CvBed3 {
    let x = CvBed3 { chrom: cols[0].to_string(), start: cv_parse_u64(r, cols[1], "start"), end: cv_parse_u64(r, cols[2], "end") };
    if x.start > x.end {
        r.fail("start is past end");
    }
    x
}

fn cv_bed6_of(r: &CvLineReader, cols: &[&str]) -> CvBed6 {
    let b = cv_bed3_of(r, cols);
    CvBed6 {
        chrom: b.chrom,
        start: b.start,
        end: b.end,
        name: cols[3].to_string(),
        score: cv_parse_bed_score(r, cols[4]),
        strand: cv_parse_strand(r, cols[5]),
    }
}

fn cv_bed12_of(r: &CvLineReader, cols: &[&str]) -> CvBed12 {
    let b = cv_bed6_of(r, cols);
    let mut x = CvBed12 {
        chrom: b.chrom,
        start: b.start,
        end: b.end,
        name: b.name,
        score: b.score,
        strand: b.strand,
        thickStart: cv_parse_u64(r, cols[6], "thickStart"),
        thickEnd: cv_parse_u64(r, cols[7], "thickEnd"),
        rgb: cv_parse_rgb(r, cols[8]),
        blocks: Vec::new(),
    };
    if x.thickStart > x.thickEnd || x.thickStart < x.start || x.thickEnd > x.end {
        r.fail("thickStart and thickEnd must lie in order within the record");
    }
    let count = cv_parse_u64(r, cols[9], "blockCount");
    let list = |s: &str, what: &str| -> Vec<u64> {
        s.split(',').filter(|x| !x.is_empty()).map(|x| cv_parse_u64(r, x, what)).collect()
    };
    let sizes = list(cols[10], "blockSize");
    let starts = list(cols[11], "blockStart");
    if count == 0 || sizes.len() as u64 != count || starts.len() as u64 != count {
        r.fail("blockCount does not match blockSizes and blockStarts");
    }
    let mut prev = x.start;
    for i in 0..count as usize {
        let bs = x.start + starts[i];
        let be = bs + sizes[i];
        if if i == 0 { bs != x.start } else { bs < prev } {
            r.fail("blocks must start at chromStart, ascending and apart");
        }
        x.blocks.push((bs, be));
        prev = be;
    }
    if prev != x.end {
        r.fail("the last block must end at chromEnd");
    }
    x
}

fn cv_stream_bed_n<T, F: Fn(&CvLineReader, &[&str]) -> T, S: Fn(&Vec<T>) -> R, R>(path: &str, n: usize, of: F, sink: S) {
    let mut r = CvLineReader::open(path);
    let mut out = CvBatcher::new(&sink, CV_BATCH_TREES);
    let mut raw = Vec::new();
    while r.next(&mut raw) {
        let line = cv_utf8(&raw);
        if cv_bed_skip(&line) {
            continue;
        }
        let cols = cv_bed_columns(&r, &line, n);
        let x = of(&r, &cols);
        out.add(x, 1);
    }
    out.flush();
}

pub fn cv_stream_bed3<S: Fn(&Vec<CvBed3>) -> R, R>(_bio: i64, path: &String, sink: S) {
    cv_stream_bed_n(path, 3, cv_bed3_of, sink)
}

pub fn cv_stream_bed6<S: Fn(&Vec<CvBed6>) -> R, R>(_bio: i64, path: &String, sink: S) {
    cv_stream_bed_n(path, 6, cv_bed6_of, sink)
}

pub fn cv_stream_bed12<S: Fn(&Vec<CvBed12>) -> R, R>(_bio: i64, path: &String, sink: S) {
    cv_stream_bed_n(path, 12, cv_bed12_of, sink)
}

fn cv_bed6_cols(s: &mut String, chrom: &str, start: u64, end: u64, name: &str, score: f64, strand: BioStrand) {
    use std::fmt::Write;
    let _ = write!(s, "{}\t{}\t{}\t{}\t{}\t{}", chrom, start, end, name, cv_format_bed_score(score), cv_strand_char(strand));
}

pub fn cv_format_bed3(_bio: i64, batch: &Vec<CvBed3>) -> String {
    use std::fmt::Write;
    let mut s = String::new();
    for x in batch {
        let _ = writeln!(s, "{}\t{}\t{}", x.chrom, x.start, x.end);
    }
    s
}

pub fn cv_format_bed6(_bio: i64, batch: &Vec<CvBed6>) -> String {
    let mut s = String::new();
    for x in batch {
        cv_bed6_cols(&mut s, &x.chrom, x.start, x.end, &x.name, x.score, x.strand);
        s.push('\n');
    }
    s
}

pub fn cv_format_bed12(_bio: i64, batch: &Vec<CvBed12>) -> String {
    use std::fmt::Write;
    let mut s = String::new();
    for x in batch {
        if x.blocks.is_empty() {
            panic!("a BED12 record needs at least one block");
        }
        cv_bed6_cols(&mut s, &x.chrom, x.start, x.end, &x.name, x.score, x.strand);
        let mut sizes = String::new();
        let mut starts = String::new();
        for &(a, b) in &x.blocks {
            let _ = write!(sizes, "{},", b - a);
            let _ = write!(starts, "{},", a - x.start);
        }
        let _ = writeln!(s, "\t{}\t{}\t{}\t{}\t{}\t{}", x.thickStart, x.thickEnd, cv_format_rgb(&x.rgb), x.blocks.len(), sizes, starts);
    }
    s
}


// Writers
// -------
//
// A writer receives a producer and hands it a sink that writes each batch.
// The producer gets the sink as a morloc function value; a Rust closure
// becomes one through rustmorloc's blanket impl.

pub type CvSink<A> = rustmorloc::FnValue1<Vec<A>, ()>;

fn cv_write_with<A: 'static, P, R>(path: &str, produce: P, format: fn(&Vec<A>) -> String)
where
    P: Fn(&CvSink<A>) -> R,
{
    let out = std::sync::Arc::new(std::sync::Mutex::new(Some(CvWriter::create(path))));
    let inner = out.clone();
    let sink: CvSink<A> = std::sync::Arc::new(move |xs: &Vec<A>| {
        let text = format(xs);
        inner.lock().unwrap_or_else(|p| p.into_inner()).as_mut().unwrap().write(text.as_bytes());
    });
    produce(&sink);
    drop(sink);
    let w = out.lock().unwrap_or_else(|p| p.into_inner()).take().unwrap();
    w.close();
}

pub fn cv_write_fasta<P: Fn(&CvSink<BioNamedSeq>) -> R, R>(_bio: i64, path: &String, produce: P) {
    cv_write_with(path, produce, |xs| cv_format_fasta(0, xs))
}

pub fn cv_write_fastq<P: Fn(&CvSink<BioSeqRead>) -> R, R>(_bio: i64, path: &String, produce: P) {
    cv_write_with(path, produce, |xs| cv_format_fastq(0, xs))
}

pub fn cv_write_fastq_pairs<P: Fn(&CvSink<(BioSeqRead, BioSeqRead)>) -> R, R>(_bio: i64, path1: &String, path2: &String, produce: P) {
    let out = std::sync::Arc::new(std::sync::Mutex::new(Some((CvWriter::create(path1), CvWriter::create(path2)))));
    let inner = out.clone();
    let sink: CvSink<(BioSeqRead, BioSeqRead)> = std::sync::Arc::new(move |xs: &Vec<(BioSeqRead, BioSeqRead)>| {
        let (mut s1, mut s2) = (Vec::new(), Vec::new());
        for (a, b) in xs {
            cv_fastq_text(&mut s1, a);
            cv_fastq_text(&mut s2, b);
        }
        let mut ws = inner.lock().unwrap_or_else(|p| p.into_inner());
        let ws = ws.as_mut().unwrap();
        ws.0.write(&s1);
        ws.1.write(&s2);
    });
    produce(&sink);
    drop(sink);
    let (w1, w2) = out.lock().unwrap_or_else(|p| p.into_inner()).take().unwrap();
    w1.close();
    w2.close();
}

pub fn cv_write_gff3<P: Fn(&CvSink<CvGffRoot>) -> R, R>(_bio: i64, path: &String, produce: P) {
    let out = std::sync::Arc::new(std::sync::Mutex::new(Some((CvWriter::create(path), 0usize))));
    out.lock().unwrap_or_else(|p| p.into_inner()).as_mut().unwrap().0.write(b"##gff-version 3\n");
    let inner = out.clone();
    let sink: CvSink<CvGffRoot> = std::sync::Arc::new(move |xs: &Vec<CvGffRoot>| {
        let mut st = inner.lock().unwrap_or_else(|p| p.into_inner());
        let st = st.as_mut().unwrap();
        let mut s = String::new();
        for root in xs {
            cv_gff3_text(&mut s, root, "bio_node_", &mut st.1);
        }
        st.0.write(s.as_bytes());
    });
    produce(&sink);
    drop(sink);
    let (w, _) = out.lock().unwrap_or_else(|p| p.into_inner()).take().unwrap();
    w.close();
}

pub fn cv_write_gtf<P: Fn(&CvSink<CvGffRoot>) -> R, R>(_bio: i64, path: &String, produce: P) {
    cv_write_with(path, produce, |xs| cv_format_gtf(0, xs))
}

pub fn cv_write_bed3<P: Fn(&CvSink<CvBed3>) -> R, R>(_bio: i64, path: &String, produce: P) {
    cv_write_with(path, produce, |xs| cv_format_bed3(0, xs))
}

pub fn cv_write_bed6<P: Fn(&CvSink<CvBed6>) -> R, R>(_bio: i64, path: &String, produce: P) {
    cv_write_with(path, produce, |xs| cv_format_bed6(0, xs))
}

pub fn cv_write_bed12<P: Fn(&CvSink<CvBed12>) -> R, R>(_bio: i64, path: &String, produce: P) {
    cv_write_with(path, produce, |xs| cv_format_bed12(0, xs))
}


// Reference products
// ------------------

// The first word of each header in a FASTA file, in order.
pub fn cv_fasta_names(_bio: i64, path: &String) -> Vec<String> {
    let mut r = CvLineReader::open(path);
    let mut line = Vec::new();
    let mut out = Vec::new();
    while r.next(&mut line) {
        if line.first() == Some(&b'>') {
            out.push(cv_utf8(&line[1..]).split_whitespace().next().unwrap_or("").to_string());
        }
    }
    out
}

// Writes the spliced sequence of every model as FASTA, genome sequence by
// genome sequence. A model's `mapping.dst` indexes `names`; a genome record
// is matched to the models on the sequence of its name (first header word).
// Returns the names in the order written.
struct CvTxWriter {
    by_name: std::collections::HashMap<String, Vec<BioTxModel<String>>>,
    w: CvWriter,
    written: Vec<String>,
}

impl CvTxWriter {
    fn new(names: &Vec<String>, models: &Vec<BioTxModel<String>>, out: &String) -> CvTxWriter {
        let mut by_name: std::collections::HashMap<String, Vec<BioTxModel<String>>> = std::collections::HashMap::new();
        for m in models {
            let d = m.mapping.dst;
            if d < 0 || d as usize >= names.len() {
                panic!("writeTranscriptFasta: transcript {} is on sequence index {}, not one of the {} names", m.ann, d, names.len());
            }
            by_name.entry(names[d as usize].clone()).or_default().push(m.clone());
        }
        CvTxWriter { by_name, w: CvWriter::create(out), written: Vec::with_capacity(models.len()) }
    }

    fn add(&mut self, batch: &Vec<BioNamedSeq>) {
        for g in batch {
            let name = g.ann.split_whitespace().next().unwrap_or("");
            if let Some(ms) = self.by_name.remove(name) {
                let mut text = Vec::new();
                for m in &ms {
                    let e = BioSequence { ann: m.ann.clone(), bases: bio_extract(&m.mapping, &g.bases) };
                    cv_fasta_text(&mut text, &e);
                    self.written.push(m.ann.clone());
                }
                self.w.write(&text);
            }
        }
    }

    fn finish(self, genome: &str) -> Vec<String> {
        if let Some((name, ms)) = self.by_name.iter().min_by(|a, b| a.0.cmp(b.0)) {
            panic!("writeTranscriptFasta: transcript {} is on sequence {}, which {} lacks", ms[0].ann, name, genome);
        }
        self.w.close();
        self.written
    }
}

pub fn cv_write_transcript_fasta(_bio: i64, genome: &String, names: &Vec<String>, models: &Vec<BioTxModel<String>>, out: &String) -> Vec<String> {
    let w = std::cell::RefCell::new(CvTxWriter::new(names, models, out));
    cv_stream_fasta(0, genome, |batch: &Vec<BioNamedSeq>| w.borrow_mut().add(batch));
    w.into_inner().finish(genome)
}

pub fn cv_write_transcript_fasta_pull<P>(_bio: i64, names: &Vec<String>, models: &Vec<BioTxModel<String>>, out: &String, pull: P) -> Vec<String>
where
    P: Fn() -> (bool, String, Vec<BioNamedSeq>),
{
    let mut w = CvTxWriter::new(names, models, out);
    cv_drain_pull("writeTranscriptFastaPull", pull, |batch| w.add(batch));
    w.finish("the genome")
}

// Calls `f` on each batch of a pull until it is exhausted; a failed pull is
// an error.
fn cv_drain_pull<T, P, F>(what: &str, pull: P, mut f: F)
where
    P: Fn() -> (bool, String, Vec<T>),
    F: FnMut(&Vec<T>),
{
    loop {
        let (ok, msg, xs) = pull();
        if !ok {
            panic!("{}: {}", what, msg);
        }
        if xs.is_empty() {
            return;
        }
        f(&xs);
    }
}


pub fn cv_write_fasta_pull<P>(_bio: i64, path: &String, pull: P) -> Vec<String>
where
    P: Fn() -> (bool, String, Vec<BioNamedSeq>),
{
    let mut w = CvWriter::create(path);
    let mut names = Vec::new();
    cv_drain_pull("writeFastaPull", pull, |batch| {
        let mut text = Vec::new();
        for e in batch {
            names.push(e.ann.split_whitespace().next().unwrap_or("").to_string());
            cv_fasta_text(&mut text, e);
        }
        w.write(&text);
    });
    w.close();
    names
}

#[derive(Clone, Debug)]
pub struct CvGtfLine {
    pub seqid: String,
    pub origin: String,
    pub kind: String,
    pub part: BioSegment,
    pub score: Option<f64>,
    pub phase: BioPhase,
    pub attrs: String,
}

pub fn cv_stream_gtf_lines<S: Fn(&Vec<CvGtfLine>) -> R, R>(_bio: i64, path: &String, sink: S) {
    let mut r = CvLineReader::open(path);
    let mut out = CvBatcher::new(&sink, CV_BATCH_TREES);
    let mut raw = Vec::new();
    while r.next(&mut raw) {
        if raw.is_empty() || raw[0] == b'#' {
            continue;
        }
        let line = cv_utf8(&raw);
        let (g, attr_col) = cv_parse_gff_columns(&r, &line);
        let attrs = cv_parse_gtf_attrs(&r, &attr_col);
        out.add(
            CvGtfLine { seqid: g.seqid, origin: g.origin, kind: g.kind, part: g.part, score: g.score, phase: g.phase, attrs: cv_attrs_text(&attrs) },
            1,
        );
    }
    out.flush();
}

pub fn cv_gtf_trees(_bio: i64, lines: &Vec<CvGtfLine>) -> Vec<CvGffRoot> {
    let roots = std::cell::RefCell::new(Vec::new());
    let it = lines.iter().enumerate().map(|(i, l)| {
        (
            CvGffLine { seqid: l.seqid.clone(), origin: l.origin.clone(), kind: l.kind.clone(), part: l.part, score: l.score, phase: l.phase },
            cv_attrs_parse(&l.attrs),
            i,
        )
    });
    let at = std::cell::Cell::new(0usize);
    cv_gtf_build(
        it.map(|(g, a, i)| {
            at.set(i);
            (g, a)
        }),
        |m: &str| format!("GTF line {}: {}", at.get() + 1, m),
        |xs: &Vec<CvGffRoot>| roots.borrow_mut().extend(xs.iter().cloned()),
    );
    roots.into_inner()
}

pub fn cv_filter_gtf_lines(_bio: i64, names: &Vec<String>, check_tx: bool, lines: &Vec<CvGtfLine>) -> Vec<CvGtfLine> {
    let keep: std::collections::HashSet<&str> = names.iter().map(|s| s.as_str()).collect();
    lines
        .iter()
        .filter(|l| {
            keep.contains(l.seqid.as_str())
                && (!check_tx || cv_attr_get(&cv_attrs_parse(&l.attrs), "transcript_id").map_or(false, |v| v.iter().any(|t| !t.is_empty())))
        })
        .cloned()
        .collect()
}

#[allow(non_snake_case)]

// Read-pair pulls over FASTQ text
// -------------------------------
//
// A pull is a handle into a process-local table of open readers; `next`
// returns the next batch (empty at the end) and drops the reader then.

struct CvPairReader {
    runs: std::collections::VecDeque<(String, String)>,
    cur: Option<(CvLineReader, CvLineReader, String, String)>,
}

fn cv_pair_readers() -> &'static std::sync::Mutex<std::collections::HashMap<i64, CvPairReader>> {
    static R: std::sync::OnceLock<std::sync::Mutex<std::collections::HashMap<i64, CvPairReader>>> = std::sync::OnceLock::new();
    R.get_or_init(|| std::sync::Mutex::new(std::collections::HashMap::new()))
}

pub fn cv_open_pairs(_bio: i64, r1: &Vec<String>, r2: &Vec<String>) -> i64 {
    if r1.len() != r2.len() {
        panic!("openPairs: {} first-mate files but {} second-mate files", r1.len(), r2.len());
    }
    static NEXT: std::sync::atomic::AtomicI64 = std::sync::atomic::AtomicI64::new(1);
    let h = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let runs = r1.iter().cloned().zip(r2.iter().cloned()).collect();
    cv_pair_readers().lock().unwrap_or_else(|p| p.into_inner()).insert(h, CvPairReader { runs, cur: None });
    h
}

fn cv_next_pairs_batch(rd: &mut CvPairReader) -> Vec<(BioSeqRead, BioSeqRead)> {
    let mut out = Vec::new();
    let mut weight = 0usize;
    let (mut h, mut s, mut p, mut q) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    while weight < CV_BATCH_BYTES {
        if rd.cur.is_none() {
            match rd.runs.pop_front() {
                None => break,
                Some((a, b)) => rd.cur = Some((CvLineReader::open(&a), CvLineReader::open(&b), a, b)),
            }
        }
        let (ra, rb, pa, pb) = rd.cur.as_mut().unwrap();
        let a = cv_next_fastq(ra, &mut h, &mut s, &mut p, &mut q);
        let b = cv_next_fastq(rb, &mut h, &mut s, &mut p, &mut q);
        match (a, b) {
            (Some(a), Some(b)) => {
                weight += a.ann.len() + b.ann.len() + 2 * (a.bases.bases.len() + b.bases.bases.len());
                out.push((a, b));
            }
            (None, None) => rd.cur = None,
            _ => panic!("mate files {} and {} hold different numbers of reads", pa, pb),
        }
    }
    out
}

pub fn cv_next_pairs(_bio: i64, h: i64) -> (bool, String, Vec<(BioSeqRead, BioSeqRead)>) {
    let mut table = cv_pair_readers().lock().unwrap_or_else(|p| p.into_inner());
    let Some(rd) = table.get_mut(&h) else { return (true, String::new(), Vec::new()) };
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| cv_next_pairs_batch(rd))) {
        Ok(xs) => {
            if xs.is_empty() {
                table.remove(&h);
            }
            (true, String::new(), xs)
        }
        Err(e) => {
            table.remove(&h);
            let msg = e
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string()))
                .unwrap_or_else(|| "read error".to_string());
            (false, msg, Vec::new())
        }
    }
}

struct CvReadReader {
    runs: std::collections::VecDeque<String>,
    cur: Option<(CvLineReader, String)>,
}

fn cv_read_readers() -> &'static std::sync::Mutex<std::collections::HashMap<i64, CvReadReader>> {
    static R: std::sync::OnceLock<std::sync::Mutex<std::collections::HashMap<i64, CvReadReader>>> = std::sync::OnceLock::new();
    R.get_or_init(|| std::sync::Mutex::new(std::collections::HashMap::new()))
}

pub fn cv_open_reads(_bio: i64, runs: &Vec<String>) -> i64 {
    static NEXT: std::sync::atomic::AtomicI64 = std::sync::atomic::AtomicI64::new(1);
    let h = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    cv_read_readers().lock().unwrap_or_else(|p| p.into_inner()).insert(h, CvReadReader { runs: runs.iter().cloned().collect(), cur: None });
    h
}

fn cv_next_reads_batch(rd: &mut CvReadReader) -> Vec<BioSeqRead> {
    let mut out = Vec::new();
    let mut weight = 0usize;
    let (mut h, mut s, mut p, mut q) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    while weight < CV_BATCH_BYTES {
        if rd.cur.is_none() {
            match rd.runs.pop_front() {
                None => break,
                Some(a) => rd.cur = Some((CvLineReader::open(&a), a)),
            }
        }
        let (r, _) = rd.cur.as_mut().unwrap();
        match cv_next_fastq(r, &mut h, &mut s, &mut p, &mut q) {
            Some(a) => {
                weight += a.ann.len() + 2 * a.bases.bases.len();
                out.push(a);
            }
            None => rd.cur = None,
        }
    }
    out
}

pub fn cv_next_reads(_bio: i64, h: i64) -> (bool, String, Vec<BioSeqRead>) {
    let mut table = cv_read_readers().lock().unwrap_or_else(|p| p.into_inner());
    let Some(rd) = table.get_mut(&h) else { return (true, String::new(), Vec::new()) };
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| cv_next_reads_batch(rd))) {
        Ok(xs) => {
            if xs.is_empty() {
                table.remove(&h);
            }
            (true, String::new(), xs)
        }
        Err(e) => {
            table.remove(&h);
            let msg = e
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string()))
                .unwrap_or_else(|| "read error".to_string());
            (false, msg, Vec::new())
        }
    }
}
