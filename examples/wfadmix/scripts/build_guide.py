"""Build both release PDFs from the example directory. Requires reportlab and matplotlib fonts."""
import argparse
import csv
import json
from math import sqrt
from pathlib import Path
from xml.sax.saxutils import escape

from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import Paragraph

ROOT = Path(__file__).resolve().parents[1]
W, H = A4
M = 43
L = W - 2 * M
NAVY, INK, SUB, TEAL = "#15364C", "#1D3747", "#425F71", "#006D69"
LIGHT, MINT, SKY, WHITE = "#F1F5F7", "#E2F3EF", "#E9F1FA", "#FFFFFF"
EDGE, GOLD, AMBER, BLUE = "#C8D9DF", "#8E501B", "#FDF2E1", "#2E5D92"
AOU = "https://support.researchallofus.org/hc/en-us/articles/"
URLS = {
    "phase3": "https://www.internationalgenome.org/data-portal/data-collection/phase3",
    "flarepaper": "https://pubmed.ncbi.nlm.nih.gov/36610402/",
    "rfmix": "https://github.com/slowkoni/rfmix/blob/master/MANUAL.md",
    "gnomixcode": "https://github.com/AI-sandbox/gnomix/tree/558f9407c51b37ae5d2f6caf09eb74e2fcf52e8b",
    "gnomix": "https://www.nature.com/articles/s41467-026-75391-0",
    "mosaic": "https://pmc.ncbi.nlm.nih.gov/articles/PMC6614886/",
    "dosage": "https://academic.oup.com/g3journal/article/15/8/jkaf122/8157339",
    "dictionary": AOU + "360033200232-Data-Dictionaries",
    "issue": AOU + "52422066751252-Incremental-Data-Change-for-Curated-Data-Repository-Version-9-Genomic-Data",
    "lai": AOU + "54025043766548-Incremental-Data-Change-for-Curated-Data-Repository-Version-9-Local-Ancestry-Inference-and-Multi-omics-Data-Updates",
    "policy": AOU + "22346276580372-Data-and-Statistics-Dissemination-Policy",
    "beagle": "https://faculty.washington.edu/browning/beagle/beagle.html",
    "flare": "https://github.com/browning-lab/flare",
    "map": "https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/",
    "wang": "https://doi.org/10.1038/s41586-026-11039-9",
    "guan": "https://doi.org/10.1038/s41588-025-02118-0",
    "veller": "https://doi.org/10.1073/pnas.2401379121",
}


# Population SDs over matched scored offspring before design-specific exclusions.
# The source tables retain their simulation units for reproducibility.
CHR_SD = 3.8126411169657386  # 225 offspring, chromosome seed 1167
GRM_SD = 1.256138999249333   # 4,160 offspring, GRM seed 2940


def generation_scales():
    path = ROOT / "results/equilibrium" / "trajectories.tsv"
    with path.open() as f:
        scales = {r["scenario"]: sqrt(float(r["var_y"])) for r in csv.DictReader(f, delimiter="\t")
                  if int(r["generation"]) == 20}
    scales["enrolled"] = scales["both"]
    return scales


def fonts(folder):
    if not folder:
        import matplotlib
        folder = Path(matplotlib.get_data_path()) / "fonts/ttf"
    for name, file in [("Sans", "Sans"), ("Bold", "Sans-Bold"), ("Mono", "SansMono"),
                       ("Body", "Serif"), ("Heavy", "Serif-Bold")]:
        pdfmetrics.registerFont(TTFont(name, str(folder / ("DejaVu"+file+".ttf"))))
    pdfmetrics.registerFontFamily("Body", normal="Body", bold="Heavy")
    pdfmetrics.registerFontFamily("Sans", normal="Sans", bold="Bold")


def read(path):
    return json.loads((ROOT / "results" / path).read_text())


def ref(key, label):
    return f'<link href="{URLS[key]}" color="{TEAL}"><u>{escape(label)}</u></link>'


def width(s, f, size):
    return pdfmetrics.stringWidth(s, f, size)


class Guide:
    def __init__(self, path, single=False):
        self.c = Canvas(str(path), pagesize=A4, invariant=True, pageCompression=1)
        self.c.setAuthor("SNIPar • WFAdmix")
        self.c.setTitle("Within-family admixture in SNIPar" + (" | Release note" if single else " | Workflow and worked examples"))
        self.page = 0
        self.single = single

    def box(self, x, y, w, h, fill, r=0):
        self.c.setFillColor(HexColor(fill))
        self.c.roundRect(x, H-y-h, w, h, r, stroke=0, fill=1)

    def line(self, x, y, xx, yy, col=EDGE, thick=.8):
        self.c.setStrokeColor(HexColor(col))
        self.c.setLineWidth(thick)
        self.c.line(x, H-y, xx, H-yy)

    def label(self, x, y, text, font="Sans", size=9, col=INK, align="left", limit=None):
        w = width(text, font, size)
        left = x - (w if align == "right" else w/2 if align == "center" else 0)
        if left < M-1 or left+w > W-M+1 or (limit and w > limit+.3):
            raise ValueError((self.page, text, w, limit))
        self.c.setFillColor(HexColor(col))
        self.c.setFont(font, size)
        self.c.drawString(left, H-y, text)

    def start(self, section, title, deck):
        self.page += 1
        c = self.c
        key = "p"+str(self.page)
        c.bookmarkPage(key)
        c.addOutlineEntry(title, key)
        self.label(M, 35, "SNIPar", "Bold", 11.5, NAVY)
        self.label(M+54, 35, "/   WFAdmix", "Sans", 10, TEAL)
        self.label(W-M, 35, section.upper(), "Bold", 8.4, TEAL, "right")
        self.line(M, 47, W-M, 47)
        self.box(M, 45.7, 41, 2.6, TEAL)
        self.label(M, 85, title, "Bold", 24 if self.page==1 else 21.4, NAVY)
        self.y = 99
        self.para(deck, size=11.3, lead=16.7, gap=15, col=SUB)
        self.line(M, 788, W-M, 788)
        self.label(M, 808, "DEVELOPMENT BRANCH    /    15 DEC 2026", "Bold", 7.8, SUB)
        self.label(W-M, 808, "RELEASE NOTE" if self.single else f"METHODS & IMPLEMENTATION     /     {self.page:02d}", "Bold", 7.8, TEAL, "right")

    def end(self):
        print(self.page, round(self.y), "of 784")
        if self.y > 786:
            raise ValueError("Page overflow")
        self.c.showPage()

    def paragraph(self, s, w, size=10.2, lead=15, col=INK, font="Body"):
        p = Paragraph(s, ParagraphStyle("text", fontName=font, fontSize=size, leading=lead,
                                        textColor=HexColor(col), splitLongWords=False))
        return p, p.wrap(w, H)[1]

    def para(self, s, gap=11, **kw):
        p, h = self.paragraph(s, L, **kw)
        p.drawOn(self.c, M, H-self.y-h)
        self.y += h+gap

    def h(self, s):
        self.label(M, self.y+14, s, "Bold", 13.1, NAVY)
        self.y += 23

    def note(self, heading, s, warn=False):
        p, h = self.paragraph(s, L-28, 9.3, 13.2, font="Sans")
        self.box(M, self.y, L, h+39, AMBER if warn else MINT, 5)
        self.label(M+14, self.y+16, heading, "Bold", 9.6, GOLD if warn else TEAL)
        p.drawOn(self.c, M+14, H-self.y-26-h)
        self.y += h+53

    def code(self, lines, size=8.75):
        lines = lines.strip("\n").splitlines()
        h = len(lines)*12.2 + 18
        self.box(M, self.y, L, h, LIGHT, 4)
        self.box(M, self.y+3, 2, h-6, TEAL)
        for i, line in enumerate(lines):
            self.label(M+11, self.y+18+i*12.2, line, "Mono", size, NAVY, limit=L-20)
        self.y += h+13

    def table(self, headings, rows, cols, align=(), emph=(), row=24, size=9.1):
        assert sum(cols) <= L and len(headings) == len(cols)
        for j, cells in enumerate([headings]+rows):
            assert len(cells) == len(cols)
            hi = j-1 in emph
            self.box(M, self.y, L, row, NAVY if j==0 else MINT if hi else LIGHT if j%2 else WHITE)
            x = M
            for k, (cell, w) in enumerate(zip(cells, cols)):
                r = k in align
                self.label(x+w-8 if r else x+8, self.y+row/2+3.2, str(cell),
                           "Bold" if hi or not j else "Sans", size if j else min(8.65, size),
                           WHITE if not j else TEAL if hi else INK,
                           "right" if r else "left", w-15)
                x += w
            self.y += row
        self.line(M, self.y, W-M, self.y)
        self.y += 14

    def arrow(self, x, top, bottom):
        self.line(x, top, x, bottom-1, SUB, 1.1)
        for dx in (-3.2, 3.2):
            self.line(x+dx, bottom-5, x, bottom-1, SUB, 1.1)

    def flow(self):
        rows = [
            ("Phased VCF, map, markers|Pedigree or KING + age/sex", "01   Screen families|workbench", "families.tsv, qc/map.tsv|qc/phased.vcf"),
            ("train.vcf + unrelated.txt|map.tsv + markers.tsv", "02   Select sources|workbench + learn fit", "grid/phased.vcf|model/model.npz"),
            ("model.npz, grid/phased.vcf|grid/map.tsv, unrelated.txt", "03   Group donors|learn-panel", "reference.vcf.gz|reference.tsv, sources.txt"),
            ("Pedigree or KING + age/sex|Phased VCF, map.tsv", "04   Orient child copies|phase", "phase/phased.vcf|orientation.tsv, phase.json"),
            ("phase/phased.vcf, map|donors or frozen components", "05   Call ancestry|FLARE, Gnomix or learn", "flare.anc.vcf.gz, .msp + .fb|or calls.tsv.gz directly"),
            ("FLARE VCF or .msp + .fb|phase/phased.vcf, run manifest", "06   Check copy order|lai convert or lai gnomix", "calls.tsv.gz|one row per sample and site"),
            ("calls.tsv.gz, phase/|same families and map", "07   Integrate + merge|score + workbench pipeline join", "scores.tsv|diagnostics.json"),
            ("scores.tsv, phenotype.txt|optional covariates and GRM", "08   Estimate K − 1 effects|fit or grm --scale_phen", "estimates.json|or grm.json"),
            ("Two sources, known roles|scores.tsv, phenotype.txt", "Alt.   Native score fit|pgs-export + pgs.py --robust", "scores.pgs.txt, phenotype.txt|native.effects.txt")]
        widths = (173,161,L-334)
        for i, triple in enumerate([("INPUT FILES", "pgs.py --transmission", "OUTPUT FILES")]+rows):
            x=M
            h=22 if i==0 else 33
            for k, (text, w) in enumerate(zip(triple,widths)):
                self.box(x,self.y,w-1,h,NAVY if i==0 else (SKY if i==9 else MINT) if k==1 else LIGHT,3)
                for j, part in enumerate(text.split("|")):
                    self.label(x+(w-1)/2, self.y+14 if i==0 else self.y+13+j*11,part,
                               "Bold" if i==0 or k==1 and j==0 else "Sans",8.25,
                               WHITE if not i else (BLUE if i==9 else TEAL) if k==1 else INK,
                               "center",w-5)
                x+=w
            self.y+=h
            if i in range(1,8):
                self.arrow(M+253,self.y,self.y+9)
            self.y+=9 if i else 4
        self.y+=4

    def cover(self):
        self.start("Release note   /   Statistical genetics", "Within-family admixture in SNIPar",
                   "Start with statistically phased VCFs and unknown ancestry. Estimate the association of a trait with inherited ancestry differences among relatives.")
        self.flow()
        self.para("Run <b>pgs.py --transmission</b> followed by the command in the middle column. Supply --pedigree or --king with --agesex. Use one source model across batches. Direct projection skips steps 3 and 6.",size=9.7,lead=14)
        self.para("<b>Read the scale.</b> With --scale_phen, each slope is in phenotype SDs per full source fraction replacing the baseline. The exposure stays on its original scale. Do not infer eligibility from tiny positive ancestry calls.",size=9.7,lead=14)
        self.note("Chromosome 22  /  150 simulated families from 1000 Genomes",
                  "With switch errors and donors grouped without source labels, FLARE correctly labeled 97.97% of haplotype length and Gnomix 97.50%. Gnomix had slightly smaller error in within-family contrasts. The paired comparison was inconclusive.")
        self.end()

    def quick(self):
        self.start("Getting started   /   Development branch", "Install and verify the workflow",
                   "Use the SNIPar development checkout. The first run checks the command and file interfaces with synthetic families. The main experiment uses chromosome 22.")
        self.h("Install from the repository root in a clean environment")
        self.code(r"""python -m pip install .
cd examples/wfadmix
pgs.py --transmission --help
umask 077
python run.py workbench pipeline demo --out runs/input
bash scripts/workbench_pipeline.sh run runs/input runs/demo \
  --pedigree runs/input/pedigree.txt --phenofile runs/input/phenotype.txt \
  --phen height --scale_phen
cat runs/demo/estimates.json""")
        self.para("Use Python 3.12, the development build dependencies and Bash. Run all examples from examples/wfadmix, using fresh output directories. Use python run.py for the simulations.")
        self.h("Expected outputs from the software check")
        self.table(["Under runs/demo/", "Expected result"], [
            ["plan.json", "48 families, three intact batches, two chromosomes"],
            ["model/diagnostics.json", "Two components selected from K = 1, 2, 3, 4"],
            ["batches/00001/phase/", "phased.vcf, orientation.tsv and phase.json"],
            ["scores.tsv", "88 child rows with coverage, before phenotype join"],
            ["estimates.json", "2.389 SD for C1 replacing C2, SE 0.745"],
            ["COMPLETE", "All requested stages finished"]], [171,338], row=22)
        self.para("The phenotype SD uses 88 scored offspring. Coverage and design checks leave 87 children in 47 families. This test includes synthetic switches. Page 12 starts the chromosome experiment.")
        self.h("Jump to a section")
        for pg, desc in [(3,"File conventions and manual commands"),(4,"Parental origin, unknown sources and choice of local ancestry method"),(7,"Scores, joint contrasts, uncertainty and sparse relatedness"),(10,"When to reuse pgs.py and how to check its robust estimate"),(12,"Reproduce the 1000 Genomes experiment and compare callers"),(18,"Budget memory, disk and CPU time"),(19,"Track ancestry and phenotype assortment through generation 20"),(22,"Rehearse All of Us, run a private pilot and check donor transfer"),(26,"PC projections, transmission checks and negative controls"),(27,"Interpretation, safeguards and references")]:
            self.label(M+1,self.y+10,f"{pg:02d}","Bold",9.2,TEAL)
            self.label(M+30,self.y+10,desc,"Sans",9.4,NAVY)
            self.c.linkRect("", "p"+str(pg), (M,H-self.y-14,W-M,H-self.y+2), relative=0, thickness=0)
            self.y+=17
        self.end()

    def files(self):
        self.start("Implementation   /   SNIPar inputs", "Use native pedigrees and phenotypes",
                   "Run the small, known-ancestry fixture below to isolate the family interfaces. Page 2 exercises the full pipeline, including unlabeled discovery and local ancestry inference.")
        self.h("Choose one relationship source and keep it fixed")
        self.code(r"""python run.py workbench demo --out toy
p=toy/prepared
rel=(--pedigree toy/pedigree.txt)
# Alternatively, set this before phase and score
# rel=(--king toy/king.kin0 --agesex toy/agesex.txt)
pgs.py --transmission phase "${rel[@]}" --vcf "$p/phased.vcf" --map "$p/map.tsv" \
  --out toy/phase
cat toy/phase/phase.json""")
        self.para("Use FID IID FATHER_ID MOTHER_ID, retaining shared identifiers for untyped parents. Alternatively use KING ID1 ID2 InfType and agesex IID age sex. An optional --keep file lists one proband IID per line. Typed parents remain available. Keep nuclear families disjoint.")
        self.h("Score the known paths and attach the outcome by IID")
        self.code(r"""pgs.py --transmission score "${rel[@]}" --map "$p/map.tsv" --vcf "$p/phased.vcf" \
  --calls toy/truth.tsv --sources A B --out toy/truth
pgs.py --transmission fit --scores toy/truth/scores.tsv --axes A --baseline B \
  --phenofile toy/phenotype.txt --phen height --scale_phen --out toy/model.json
cat toy/model.json""")
        self.para("<b>Copy order matters.</b> This truth file uses the original VCF order. For estimated paths, call ancestry on toy/phase/phased.vcf, then give score that VCF and --phase-dir toy/phase. Never attach old calls to reordered copies.")
        self.para("Phenotype files start with FID IID and one or more traits. Choose --phen by name or --phen_index by one-based position. Set --missing_char if missing values differ from NA. Supply numeric controls in --covar with FID IID first. Reuse scores.tsv for other traits.")
        self.h("Substitute your phased inputs in the page 2 driver")
        self.para("Use raw.vcf, train.vcf, unrelated.txt, markers.tsv (chrom, pos, ref, alt) and map.tsv (chrom, pos, cm) on a common build. Screen the separate discovery sample for relatedness. The driver batches whole families, checks calls and fits joined scores once.")
        self.note("Two ways to check the result", "The fixture yields 2.428 SD per A replacing B (family SE 0.723). Repeat from a fresh path with KING. Compare family counts and phase decisions. Internal --families rosters also preserve unresolved parental roles in the screened Workbench workflow.")
        self.end()

    def phase(self):
        self.start("Method   /   02", "Identify the transmitting parent",
                   "Copy 1 in a statistical VCF can change parental origin along a chromosome. Infer the copy inherited from the observed parent before smoothing local ancestry along that copy.")
        self.h("Start from verified nuclear families")
        self.para("Retain shared untyped parent IDs in a pedigree to establish full siblings. Use 0 for missing IDs. With an internal roster, leave unobserved parents blank and use role1 = unknown until verified. A shared household alone cannot establish a full sibship.")
        self.para("Use one genome build and sorted autosomal, biallelic PASS SNPs with unique positions, consistent REF/ALT and complete chromosome-wide phased GT. Check duplicates, phase sets, genotype conflicts and map gaps before stripping metadata. Reject unresolved phase breaks.")
        t = self.y
        self.box(M, t, L, 144, LIGHT, 6)
        self.label(M+14, t+19, "A child’s two copies across eight illustrative markers", "Bold", 10, NAVY)
        for i, (name, pattern) in enumerate([("Input copy 1","11112222"),("Input copy 2","22221111"),("Oriented copy 1","11111111"),("Oriented copy 2","22222222")]):
            y = t+30+i*20+(11 if i>=2 else 0)
            self.label(M+14, y+12, name, "Sans", 9, SUB)
            for j, item in enumerate(pattern):
                x = M+121+46*j
                self.box(x, y, 44, 17, TEAL if item=="1" else BLUE, 2)
                self.label(x+22, y+12, "P"+item, "Bold", 8.1, WHITE, "center")
        self.label(M+14, t+133, "The input phase switches after marker 4. Reordering changes no diploid dosage.", "Sans", 8.9, SUB)
        self.y += 158
        self.h("How the phaser decides")
        self.para("A child with 0|1 and a 0|0 parent received copy 1 from that parent. When a marker permits either assignment, nearby informative genotypes contribute evidence. A second observed parent can resolve additional sites. Incompatible sites require review.")
        self.para("The two-state hidden Markov model restarts at each chromosome with equal odds. A unique anchor has error probability 0.001. Across d Morgans, the chance of an order change is (1 − exp(−2rd))/2, with r = 0.05 switches per Morgan by default. Calibrate r on held-out transmissions. This is an error in phase order, distinct from a crossover within a parent.")
        self.para("The phase step places the more probable copy first, leaves ties unchanged and masks anchor conflicts. The original orientation.tsv records the input slot, swap flag and confidence. The corrected VCF contains GT only. Pass its phase directory to score to preserve uncertainty.")
        self.note("Optional joint evidence", "For native SNIPar sibling posteriors, supply --joint 'family@.ibd.posterior.hdf5' to phase and retain the paired origin files. The adapter checks original genotypes and uses joint evidence where available. See docs/joint.md for the complete command.")
        self.end()

    def learn(self):
        self.start("Method   /   03", "Learn sources without ancestry labels",
                   "Use a separate, unrelated discovery sample to estimate a common set of components. Freeze their definitions for every chromosome, family and analysis batch.")
        self.h("1   Compare predictive performance")
        self.para("For each candidate K, the model estimates source allele frequencies F and individual mixtures Q. The expected ALT count for person i at site j is twice the inner product of their Q and F rows. Expectation maximization uses three starts and 25 iterations by default.")
        self.para("Withhold 20% of people. Estimate each held-out person’s mixture from 80% of sites and score the masked 20%. Prefer the smallest K within one paired standard error of the best mean log likelihood. Linked sites can make these scores optimistic. Repeat with different splits and marker sets.")
        model = read("chromosome/model.json")
        self.table(["K", "Held-out log likelihood", "Gap to best", "Paired SE", "Decision"],
                   [[k, f'{r["heldout_log_likelihood_per_allele"]:.6f}', f'{r["gap_to_best"]:.6f}', f'{r["paired_se"]:.6f}', d] for (k,r), d in zip(model["candidates"].items(), ["Outside 1 SE","Selected","Outside 1 SE"])],
                   [42,160,98,87,122], align=(1,2,3), emph=(1,), row=23)
        self.para("Chromosome 22 uses 192 discovery people, with 38 people and 2,029 sites held out for prediction. Refit on the full discovery set, sort by mean membership and refine allele frequencies once using linked haplotype assignments. C1, C2 and C3 identify this model only.")
        self.h("2   Allow both mosaics and single-source genomes")
        self.para("For a mosaic, each haplotype starts with the individual mixture shrunk 25% toward equal weights. Over d Morgans the model redraws a source with probability 1 − exp(−gd), using g = 10 by default. Allele frequencies give the probability of the observed allele in each state.")
        self.para("The competing model assigns one source to both copies on every chromosome, with prior weight 0.2. The decoder combines evidence across chromosomes, averages state probabilities over the two models, then outputs the most likely label and support at each site. Inspect the separate single-source weight alongside the hard calls.")
        self.code("""Pr(k → l) = exp(−gd) 1[k = l] + (1 − exp(−gd)) q[l]
Pr(ALT at j | state k) = F[j,k]""",9.3)
        self.note("When the number of sources is uncertain", "Include K = 1 when a homogeneous sample is plausible. The driver writes NO_CONTRAST for one source. For a boundary optimum, expand the grid. Check agreement across restarts and independent discovery samples before naming or comparing components.", True)
        self.end()

    def choice(self):
        self.start("Local ancestry   /   Method selection", "Choose a caller for the donor panel",
                   "A copy-specific call can connect a child’s ancestry to an observed parent. A diploid dosage alone cannot say which copy was transmitted in a duo.")
        self.h("When credible reference haplotypes are available")
        self.para(ref("flarepaper","FLARE")+" models copying along linked reference haplotypes. We chose it for phased copy assignments, per-copy probabilities and a VCF interface that permits an ordered GT check. The "+ref("flare","software")+" can reuse fixed model parameters across family batches. The reference panel and the genetic map must match the query.")
        self.para(ref("rfmix","RFMix v2")+" is a strong independent check. Its window classifiers and conditional random field use different assumptions. Here it used less memory and more wall time, with a small accuracy gap. Prefer it if it predicts held-out transmissions better for the relevant donors and phase quality. Its grid needs an explicit mapping back to the scoring markers.")
        self.h("When source labels are unknown")
        self.para("Estimate components on an independent set. If each component has well represented, high-membership donors, <b>learn-panel</b> can form candidate references. Assigning the whole donor to its largest component creates errors in admixed donors. Compare independent panels, varying the threshold and checking small groups. See page 25 for calibration.")
        self.para("If no source has defensible proxies, use the frequency HMM as an exploratory baseline. Dense linkage disequilibrium (LD) can make correlated SNPs look like independent evidence. Page 16 quantifies the resulting fragmentation. Stop interpretation when donor transfer or component resolution fails.")
        self.h("Window methods and alternatives")
        self.para(ref("gnomix","Gnomix")+" is a supervised alternative for repeated prediction. Freeze one model per chromosome and check that it sees the same SNPs across all batches. We disabled Gnofix to preserve parental assignment. Pages 15–17 compare accuracy before and after integration.")
        self.para(ref("mosaic","MOSAIC")+" can model imperfect donor surrogates through a nested copying model. A "+ref("dosage","phase-free dosage method")+" may support a diploid analysis. A duo still needs validated transmission information.")
        self.note("Validation rule", "Compare masked-parent recovery, probability calibration, transmission conflicts, fraction error, breakpoints and retained family counts. Freeze choices without examining trait effects. Agreement among callers using the same donors cannot rule out a shared donor error.",True)
        self.end()

    def models(self):
        self.start("Estimation   /   04", "Turn transmissions into trait estimates",
                   "For each source, X is the child’s diploid fraction. P and Q are the parents’ diploid fractions. T is half the source fraction on the gamete transmitted by the observed parent.")
        self.h("Use a common scale across family designs")
        self.table(["Available relatives", "Contrast D", "Adjustment"], [
            ["Both parents", "X − (P + Q)/2", "Separate P and Q, intercept, covariates"],
            ["One typed parent", "T − P/2", "P, intercept, covariates"],
            ["Full siblings only", "X − family mean", "Center outcome and covariates too"],
            ["Isolated child", "None", "Exclude from the family fit"]], [138,124,247], row=22, size=9.1)
        self.para("<b>Trio.</b> With X = 0.45 and parents at 0.60 and 0.20, D = 0.05. Parental order can be uncertain.")
        self.para("<b>Duo.</b> A transmitted haplotype at 0.70 gives T = 0.35. With P = 0.60, the deviation is 0.35 − 0.30 = 0.05. The unobserved gamete enters the residual.")
        self.para("<b>Siblings.</b> Children at 0.45 and 0.35 have centered fractions of +0.05 and −0.05. An incomplete parental design falls back to sibling differences for the whole family when possible. Each child enters once.")
        self.h("Build scores on comparable genomic intervals")
        self.para("Weight each marker by its nearest interval between the first and last retained sites. Sum lengths across chromosomes. The default uses base pairs. With --weighting cm it uses genetic distance. Mask long gaps upstream.")
        self.para("An ancestry confidence filter applies across the whole family. For a duo, an uncertain parental slot is usable if both child labels agree. Otherwise the corresponding parent and gamete interval drops out together. Check the 95% coverage threshold and vary it alongside the 0.90 origin cutoff. The default ancestry confidence threshold is zero.")
        self.h("Read the fitted coefficients")
        self.para("Fit all K − 1 axes with one omitted source. Use --scale_phen to divide the outcome by its population SD (divisor n) among phenotyped scored offspring before covariate and design exclusions. Read phenotype_sd in the report. The ancestry fractions and gamete scale do not change.")
        self.note("What identifies a slope?", "LAI errors can create false contrasts in single-source families. No universal ancestry cutoff follows. Check residual sums of squares and rank. Compare a prespecified parental screen to no screen on held-out transmissions before inspecting phenotypes.")
        self.end()

    def inference(self):
        self.start("Estimation   /   Identification", "Define the estimand and uncertainty",
                   "Let Y be a quantitative child outcome. In a K-source model omit the same baseline from every vector. A coefficient replaces that source while holding the other K − 2 fractions fixed.")
        self.h("From calls to a linear conditional model")
        self.para("Let A₁ and A₂ be source indicator vectors on the two child copies, Aₚ the copy assigned to the observed parent and w the marker interval lengths. Use each quantity’s admissible mask. In particular, T and the observed duo parent use the same retained intervals.")
        self.code("""X = Σ w(A₁ + A₂) / (2 Σ w)        T = Σ w Aₚ / (2 Σ w)
Y = X′β + family environment + child covariates + error
Y* = D′β + Z′γ + e                 E[D e | parental genomes] = 0""",9.7)
        self.para("Y* is Y or the sibling-centered outcome. Z collects the design-specific adjustments on page 7. Under fair segregation E[T | parents] = P/2. Independent meioses make a duo deviation orthogonal to the other gamete given both parents. These moments also require valid measurement and sampling. Avoid covariates downstream of inheritance.")
        self.h("Estimate a shared coefficient across the retained designs")
        self.para("Residualize D and Y* on Z separately in each stratum. Stack the residual rows in R and v. Solve by singular value decomposition. For G nuclear families, let u(f) be each family’s vector of score contributions. The family sandwich allows correlated sibling outcomes.")
        self.code("""H = (R′R)⁻¹                 b = H R′v
u(f) = R(f)′[v(f) − R(f)b]
V = G/(G − 1) H [Σ u(f)u(f)′] H
95% interval for bⱼ = bⱼ ± t(0.975, G − 1) √Vⱼⱼ""",9.6)
        self.para("The fit reports rank failures, residual sums of squares, condition number and the full covariance. For A replacing B, subtract their fitted slopes and use Vaa + Vbb − 2Vab as the variance. Fewer than 30 families triggers a warning. Related families require further modeling.")
        self.note("Heterogeneity changes the target", "For one predictor, pooled weights follow residual contrast sums of squares. Linked trait alleles can contribute through their transmission covariance. An effect γ of other siblings’ mean ancestry changes a sibship of size m’s slope by −γ/(m − 1). Report separate designs as well.")
        self.end()

    def grm(self):
        self.start("Estimation   /   05", "Account for related families",
                   "When relatives span nuclear families, use SNIPar’s sparse genetic relationship matrix (GRM) to model covariance across those families. Keep the family-only analysis for comparison.")
        self.h("Run a synthetic covariance example")
        self.code(r"""python scripts/grm_demo.py --families 2400 --out runs/grm
pgs.py --transmission grm --scores runs/grm/scores.tsv --axes A B --baseline C \
  --covariates covariate --grm runs/grm/relatives.seg --sparse-thresh .05 \
  --scale_phen --out runs/grm/model.json
python scripts/grm_validate.py --out runs/grm/check.json""")
        self.para("Alternatively use fit --grm relatives.seg --sparse_thresh .05. Supply <b>ID1 ID2 PropIBD</b>. Each unordered pair appears once. Use the coefficient of relationship, approximately 0.5 for ordinary siblings. Double conventional kinship first. Supply both within-family and cross-family edges. The reader adds unit diagonals and retains off-diagonal values strictly above the threshold.")
        self.h("Fit the transformed mixed model")
        self.para("H leaves parental designs unchanged and forms orthonormal within-family differences for sibling blocks. Let R be the sparse GRM, S indicate common nuclear family and C contain nuisance controls. With X = H[D C] the analysis fits HY by generalized least squares.")
        self.code("""V = H (σ²g R + σ²f S + σ²e I) Hᵀ
b = (Xᵀ V⁻¹ X)⁻¹ Xᵀ V⁻¹ H Y""", 10)
        self.para("Restricted maximum likelihood uses SNIPar’s sparse solves. Compare model-based SEs to a sandwich over independent connected components of the family and GRM graph. The latter needs many separate components. Check omitted kernels, boundary variances and sensitivity to the edge cutoff.")
        model=read("grm/three_source_large.json")["models"]["pooled"]
        rows=[[label]+[f"{v/GRM_SD:.3f}" for v in ((.9,-.7)[i],model["beta"][i],model["se"][i],model["component_sandwich"]["se"][i])]
              for i,label in enumerate(("A replacing C","B replacing C"))]
        self.table(["SD per full fraction", "Generating", "Fitted", "Model SE", "Graph SE"],rows, [144,100,80,91,94], align=(1,2,3,4), row=23)
        self.para("Of 2,400 families (4,160 children), 240 are single-source and 410 have zero raw contrast. There are 1,200 cross-family edges and 1,200 components. Phenotype SD = 1.256.")
        self.note("Independent covariance check", "Across 250 draws of 240 families, model intervals covered 94.8% on both axes. Graph intervals covered 95.6% and 94.4%. Genomic variance reached zero in 23.6% of draws. These simulations use known fractions. The SEs omit phase and ancestry model uncertainty.")
        self.end()

    def bridge(self):
        self.start("Native SNIPar   /   Two sources", "Reuse the robust PGS estimator",
                   "For one ancestry contrast, pgs.py can read precomputed scores. The exporter supplies the family columns using score’s fractions. No SNP weight file or separate ancestry fit is required.")
        self.h("Convert after phase, local ancestry and integration")
        self.table(["Column in scores.pgs.txt", "Value for the selected axis"],[
            ["FID, IID", "Nuclear family ID and child ID"],
            ["FATHER_ID, MOTHER_ID", "Observed parent IDs by verified role, otherwise NA if absent"],
            ["proband", "X, diploid fraction from 0 to 1"],
            ["sibship", "Mean X of retained siblings including self, if at least two"],
            ["paternal, maternal", "Full diploid fractions of the respective observed parents"],
            ["paternal_haplotype", "T from a typed father in a duo, otherwise missing"],
            ["maternal_haplotype", "T from a typed mother in a duo, otherwise missing"]],[156,353],row=22,size=8.7)
        self.para("Use both haplotype columns. The two source contributions to T sum to 0.5. Doubling a gamete would put the duo coefficient on a different scale. A known parent ID with unknown role is sufficient for the combined WFAdmix fit. The native export excludes that parental design. Never infer roles from copy numbers.")
        self.h("Reproduce a two-source conversion and fit")
        self.code(r"""bash scripts/demo.sh runs/pgs-input
d=runs/pgs-flare
pgs.py --transmission pgs-export --scores runs/pgs-input/flare/scores.tsv \
  --phenofile runs/pgs-input/example/phenotype.txt --scale_phen \
  --axis A --baseline B --out "$d"
pgs.py "$d/native" --robust --pgs "$d/scores.pgs.txt" \
  --phenofile "$d/phenotype.txt"
cat "$d/audit.json" "$d/native.robust.designs.txt"
grep '^robust.direct' "$d/native.effects.txt"
python scripts/pgs_bridge_compare.py --export "$d" --out "$d/comparison.json" """)
        self.para("For control variables, pass --covar at export and give the resulting covariates.txt to pgs.py with --covar. For relatedness add --grm relatives.seg --sparse_thresh .05 to pgs.py and matching --grm and --sparse-thresh options to the comparison script.")
        self.note("Scale once", "The export scales the phenotype using all 88 matched children. Leave --scale_pgs and --scale_phen off in pgs.py. Read robust.direct in SD per full change from B to A.")
        self.end()

    def native(self):
        self.start("Native SNIPar   /   Interpretation", "Check the native fit on matched rows",
                   "This two-source check uses 88 children in 48 families. KING and agesex resolve parental roles. Compare fits on the same children using the exported matched.tsv.")
        self.h("How pgs.py --robust combines designs")
        self.para("Fit the child fraction given both parental fractions in trios. In duos, fit the observed T given its parent’s score in separate maternal and paternal designs. For parentless siblings, include the supplied sibship mean with X. Each design includes an intercept and its own covariate coefficients.")
        self.para("REML estimates common residual and family variances with optional sparse relatedness. Each design uses its marginal GLS fit. For slopes b and their joint covariance C, use the native covariance-aware weights below. The robust option names the family designs. The SE is model based.")
        self.code("""w = C⁻¹1 / (1′C⁻¹1)        pooled = w′b        SE = 1 / √(1′C⁻¹1)""",9.6)
        # Aggregate results of the exact page 10 commands on the native KING fixture.
        rows=[["Sibling",48,"2.149","0.706","0.653"],
              ["Trio",20,"2.769","1.142","0.249"],
              ["Paternal duo",8,"−1.211","5.537","0.011"],
              ["Maternal duo",12,"0.202","1.922","0.088"],
              ["Native pool",88,"2.096","0.570","1.000"]]
        self.table(["A replacing B, SD","Children","Estimate","Model SE","Weight"],rows,[145,91,91,91,91],align=(1,2,3,4),emph=(4,),row=21)
        self.para("On the same rows the ordinary fit gives 1.981 SD, family SE 0.630. It combines duo roles, removes sibling means and uses one stacked regression. Unequal GLS weights and different controls matter here. The eight paternal duos carry little precision. Inspect native.robust.vcov.txt and the design exclusions before reading the pool.")
        self.h("Why retain a multivariable family fit?")
        self.para("With three sources let ΔY = 1.0 ΔA + 0.4 ΔB in SDs. For three sibling pairs (ΔA, ΔB) = (0.2, 0), (0, 0.2), (0.2, −0.2), the joint slopes are 1.0 and 0.4 relative to C. Regressing on one axis at a time gives 0.8, −0.1 and −0.7. Each trades against a different mixture of other sources.")
        self.note("Choice of interface", "Use fit or grm for K ≥ 3, unknown parental roles or explicit sibling fixed effects. The native exporter rejects extra components. With K = 1 no substitution is estimable.")
        self.end()

    def acquire(self):
        self.start("Chromosome 22   /   1 of 6", "Reproduce the chromosome experiment",
                   "Start from public phased haplotypes, preserve their local LD and simulate new families. Use known transmissions to measure the consequences of switching the order of the two copies.")
        self.h("1   Retrieve a matching GRCh37 VCF, donor table and map")
        self.para("From examples/wfadmix, use curl and unzip. These inputs are from "+ref("phase3","1000 Genomes Phase 3")+" and the "+ref("map","PLINK genetic maps")+". Verify the three hashes against inputs_sha256 in results/chromosome/simulation.json. Use private scratch for all individual files.")
        self.code(r"""set -eu
umask 077
d="$HOME/chr22-example"
mkdir -p "$d"
base=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502
curl -fL --retry 3 -o "$d/chr22.vcf.gz" \
  "$base/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
curl -fL --retry 3 -o "$d/panel.tsv" "$base/integrated_call_samples_v3.20130502.ALL.panel"
curl -fL --retry 3 -o "$d/map.zip" \
  https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh37.map.zip
unzip -p "$d/map.zip" plink.chr22.GRCh37.map > "$d/chr22.map"
shasum -a 256 "$d/chr22.vcf.gz" "$d/panel.tsv" "$d/chr22.map" """)
        self.h("2   Generate, phase, decode and fit")
        self.code(r"""r="$d/run"
python run.py chromosome simulate --vcf "$d/chr22.vcf.gz" \
  --panel "$d/panel.tsv" --map "$d/chr22.map" --out "$r" \
  --families 150 --refs 64 --min-bp 2900 --seed 1167 --switch-rate 2
python run.py chromosome run --out "$r" --k 2 3 4
cat "$r/aggregate/model.json" "$r/switch/learn_ld/audit.json" """)
        self.table(["Private output in $r", "Meaning"],[
            ["discovery.vcf.gz, map.tsv", "Anonymous training genomes and marker coordinates"],
            ["reference.vcf.gz, reference.tsv", "Same discovery donors with labeled simulation panels"],
            ["families.tsv, truth/", "Pedigree and outcomes, hidden paths for evaluation"],
            ["clean/ and switch/", "Paired statistical.vcf.gz, corrected phase/ and scores"],
            ["aggregate/", "Native audits, training diagnostics and resource records"]],[167,342],row=21,size=8.7)
        self.para("The run selects K = 3. The three-way truth audit stops on another K. Retain that result, then use a fresh sensitivity run with --k 3. For the separate train, prepare-ld, phase, project, audit and summarize commands see docs/chromosome.md.",size=9.6,lead=14)
        self.end()

    def generate(self):
        self.start("Chromosome 22   /   2 of 6", "Simulate inheritance and switch errors",
                   "The accessible span runs from 16,052,080 to 51,227,030 bp, covering 74.10 cM. All methods see the same 10,145 markers, 375 people, 225 child outcomes and 150 families.")
        self.h("Preserve local haplotype structure")
        self.para("Retain unique, complete phased PASS biallelic SNPs on the map with discovery MAF ≥ 5% and spacing ≥ 2,900 bp. Interpolate cM. Randomly permute the AFR (excluding ASW and ACB), EAS and EUR panel groups into A, B and C. These groups are simulation proxies.")
        self.para("Draw 64 discovery donors per source and another two per source per family, with no ID reused. For a parental copy use the corresponding phased donor homolog at each site of that source. Reuse it on a return to that source. Disjoint people may still be distant relatives.")
        self.h("Create the parental paths, children and outcomes")
        self.para("Every tenth couple shares one source. For the other 135, draw q from Dirichlet(2, 2, 2) and each parent’s mixture independently from Dirichlet(8q + 0.4). Draw each copy’s initial label from that mixture. Over d Morgans redraw with probability 1 − exp(−8d). This rate controls mosaic lengths. The forward mating experiment starts on page 19.")
        self.para("Start each gamete on a random homolog and switch at Poisson crossovers of rate one per Morgan. Observe 50 trios, 50 duos, 25 sibling pairs and 25 sibships of three. Generate Y in raw units with shared noise u of SD 0.65 and child noise e of SD 0.55. The resulting offspring SD is 3.812641.")
        self.code("Y = 8 X[A] − 5 X[B] + 0.8(P[A] + Q[A]) − 0.4(P[B] + Q[B]) + u + e",10)
        self.h("Introduce errors on a matched copy of the data")
        self.para("Randomize initial phase order in both conditions. In switch, introduce two Poisson exchanges per Morgan in each person. There were 564 events, with 562 odd intervals. All 3,804,375 diploid genotypes matched. Use the known rate of 0 or 2 in the pedigree HMM. This favorable test omits genotype errors, missingness and rate misspecification.")
        self.table(["Typed-parent heterozygotes", "All", "Resolved ≥ 0.90", "Wrong if resolved"],[
            ["Trios","148,183","148,151","0"],["Duos","150,610","150,399","1"],
            ["Total, switched","298,793","298,550","1"]],[173,81,126,129],align=(1,2,3),emph=(2,),row=20)
        self.para("Among adjacent child heterozygotes the number of order changes relative to true parental origin fell from 144 to 62 after maximum-posterior ordering, including uncertain sites. The high-confidence subset is a different denominator.",size=9.45,lead=13.3)
        self.end()

    def external(self):
        self.start("Chromosome 22   /   3 of 6", "Compare callers on identical families",
                   "Keep reference donors, target families and evaluation truth separate. Use the corrected phase in each condition and score every caller against the same mask and hidden paths.")
        self.h("3   Run the independent reference methods")
        self.para("Obtain "+ref("flare","FLARE")+" and "+ref("rfmix","RFMix v2")+" under their applicable terms. Set paths to the local jar and executable. The example uses FLARE 0.6.1 (5 December 2026), Java with a 2 GB heap and RFMix v2.03-r0. Each gets one thread and seed 2418.")
        self.code(r"""export FLARE_JAR=/path/to/flare.jar RFMIX=/path/to/rfmix
for c in clean switch
do
  for method in flare inferred-flare rfmix
  do
    bash scripts/benchmark_chromosome.sh "$r" "$method" "$c"
  done
done
pgs.py --transmission fit --scores "$r/switch/inferred-flare/scores.tsv" --axes C2 C3 \
  --baseline C1 --scale_phen --out "$r/switch/scaled.json" """)
        self.para("<b>Labeled FLARE.</b> Supply reference.vcf.gz, reference.tsv and plink.map. Start gen at 8 with EM and probabilities on, min-maf and min-mac zero after upstream QC. Fit each complete condition together. The VCF converter checks ordered GT. The fixed-model cohort procedure differs on page 25.")
        self.para("<b>Inferred FLARE.</b> Project discovery GT onto the frozen frequencies, retain max membership ≥ 0.60 and assign both copies of each donor to its highest component. This kept 64, 64 and 62 donors. Align C2, C3, C1 to A, B, C using the hidden donor profiles for evaluation only. The threshold was exploratory. These near-pure groups make this an optimistic test.")
        self.para("<b>RFMix.</b> Use 50-marker windows, a five-marker grid, 100 trees and eight generations. Check the phased input digest, order and coordinates. Expand each .fb.tsv posterior to the nearest physical grid point, breaking ties left. The 2,029 points were at most 22,714 bp from a scored marker. Boundary resolution depends on this choice.")
        self.h("4   Audit output files")
        self.para("Under each condition and method, inspect caller/ for timing.json, the caller log, ancestry output and calls.tsv.gz. The latter has columns chrom, pos, sample, hap1, hap2, conf1, conf2. Each method produces diagnostics.json, scores.tsv, fit.json and audit.json. Use docs/callers.md for the full commands and checks.")
        self.note("LD sensitivity", "The native frequency model over-segmented the chromosome. An exploratory rerun raised each marker likelihood to the inverse local LD score using discovery haplotypes centered within inferred groups, within both 250 kb and 0.25 cM. It used the same model and marker grid.")
        self.end()

    @staticmethod
    def benchmarks():
        for name, key in [("Frequency HMM","learn"),("HMM with LD weights","learn_ld"),
                          ("RFMix","rfmix"),("Gnomix, inferred donors","inferred-gnomix"),
                          ("Gnomix, labeled donors","gnomix"),("FLARE, inferred donors","inferred-flare"),
                          ("FLARE, labeled donors","flare")]:
            def load_run(c):
                if key.startswith("learn"):
                    return read("chromosome/"+c+key[5:]+".json")
                return read("callers/"+c+"_"+key+".json")
            yield name,load_run("clean"),load_run("switch")

    def compare(self):
        self.start("Chromosome 22   /   5 of 6", "Separate caller error from sampling",
                   "This paired draw tests software and compares ancestry measurements. The known-path fit shows how far the regression can fall from the generating coefficients even with perfect calls.")
        self.h("How much haplotype length was assigned correctly?")
        rows=[]
        for name, a,b in self.benchmarks():
            x,y=a["ancestry"],b["ancestry"]
            rows.append([name, f'{x["haplotype_bp_accuracy"]:.2%}',f'{y["haplotype_bp_accuracy"]:.2%}',
                         f'{y["global_fraction_rmse"]:.4f}',f'{y["boundaries"]["f1"]:.3f}',str(y["single_source_all_correct"])+" / 44"])
        self.table(["Method","Clean","Switch","RMSE","F1","Pure"],rows,[159,72,72,75,58,73],align=(1,2,3,4,5),emph=(5,),row=18)
        self.para("Clean and switch are bp-weighted accuracies. The remaining columns use switched data. RMSE measures error in individual diploid fractions. F1 matches changes on the same copy within 0.10 cM. Pure counts true single-source people with every call correct.")
        self.para("Despite choosing the correct K, the clean frequency HMM called 36,317 changes against 2,191 true changes. The corrected switched grid has 2,805 true changes.")
        self.h("What changed in the family regression?")
        def values(name,model):
            return [name]+[f'{model["beta"][i]/CHR_SD:.3f} ({model["se"][i]/CHR_SD:.3f})' for i in range(2)]
        oracle=b["true_transmissions"]["pooled"]
        rows=[["Generating coefficients",f"{8/CHR_SD:.3f}",f"{-5/CHR_SD:.3f}"],values("Known transmissions",oracle)]
        rows.extend(values(name,b["inferred"]["pooled"]) for name,a,b in self.benchmarks())
        self.table(["Switched, 225 children","A replacing C (SE)","B replacing C (SE)"],rows,[193,158,158],align=(1,2),emph=(1,),row=18)
        self.para("Slopes in SD per full fraction. Divide the archived slopes and SEs by the same phenotype SD of 3.812641 for all 225 offspring. Page 14 refits one model on this scale.")
        self.note("What this comparison cannot establish", "One draw gives no general ranking or bias estimate. Vary donors, switch rates, chromosomes and seeds. Family SEs condition on the fitted labels and masks.",True)
        self.end()

    def contrast(self):
        self.start("Chromosome 22   /   6 of 6", "Which caller best preserves inheritance?",
                   "The regression uses within-family deviations. An error shared by relatives may cancel, while a small error confined to a transmitted copy can matter. Compare those deviations directly.")
        self.code(r"""python -m scripts.contrast_error --root "$r" --out "$r/contrast_error.json" """)
        self.para("After all methods finish, compute each child’s contrast D on page 7 using inferred ancestry and then the true paths. Take the square root of mean squared error across the three components and the same children, before adjustment for nuisance terms. The units below are fractions. Smaller values are better.")
        methods=[("Frequency HMM","learn"),("HMM with LD weights","learn_ld"),("RFMix","rfmix"),
                 ("FLARE, labeled","flare"),("Gnomix, labeled","gnomix"),
                 ("FLARE, inferred","inferred-flare"),("Gnomix, inferred","inferred-gnomix")]
        clean,switched=read("callers/contrast_error.json")
        rows=[]
        for label,key in methods:
            stats=switched["rmse"][key]
            rows.append([label]+[f'{stats[c]:.5f}' for c in ["trios","duos","siblings","pooled"]]+
                        [f'{clean["rmse"][key]["pooled"]:.5f}'])
        self.table(["Contrast RMSE","Trio","Duo","Sibling","All","Clean, all"],rows,
                   [144,72,69,74,71,79],align=(1,2,3,4,5),emph=(4,6),row=21,size=8.9)
        self.para("The first four columns of numbers use 50 trio, 50 duo and 125 sibling children with switches. The pooled error weights each child equally. The final column repeats the calculation with clean phase. Labeled Gnomix had the smallest switched error. With clean phase, labeled FLARE had slightly smaller error.")
        self.h("How certain is the difference?")
        self.para("Resample whole families within design 5,000 times using seed 1561, keeping each draw paired across methods. The switched Gnomix minus FLARE RMSE difference was −0.00069 with a 95% percentile interval of −0.00235 to 0.00085. With inferred donors the difference was −0.00049 with interval −0.00212 to 0.00097. Both include zero.")
        self.para("This check conditions on a single chromosome, fitted models and the donor split. It omits variation from retraining. Ranking by the closeness of one fitted trait effect to its generating value can favor a method whose errors happened to offset sampling variation.")
        self.note("Recommendation for the next pilot", "Test both callers on independently held-out families. Gnomix is attractive for repeated projection on a fixed grid. FLARE matched more short-range boundaries and preserved more completely single-source calls. Gnomix can change ancestry only at its window boundaries.")
        self.end()

    def resources(self):
        self.start("Implementation   /   Capacity planning", "Budget time, memory and storage",
                   "These are observed process measurements for the chromosome example on an arm64 Mac with 12 logical CPUs. They are planning inputs for a pilot. No All of Us runtime is implied.")
        x=read("chromosome/resources.json")
        y=read("callers/resources.json")["switch"]
        g=read("callers/gnomix_resources.json")["labeled"]
        rows=[("Panel extraction and simulation",x["simulation"]),("Train and select K",x["training"]),
              ("Pedigree phase",x["switch"]["phase"]),("Frequency HMM projection",x["switch"]["project"]),
              ("LD-weighted HMM projection",x["switch"]["ld_project"]),
              ("FLARE, labeled reference",y["flare"]["caller"]),("FLARE, inferred reference",y["inferred-flare"]["caller"]),
              ("Gnomix, labeled training",g["training"]),("Gnomix, fixed-model inference",g["switch"]),
              ("RFMix, labeled reference",y["rfmix"]["caller"]),("Score and fit, labeled FLARE",y["flare"]["score"])]
        self.table(["Stage, switched where applicable","Wall s","CPU s","Peak MiB"],
                   [[n,f'{r["wall_seconds"]:.1f}',f'{r["cpu_seconds"]:.1f}',f'{r["peak_rss_bytes"]/2**20:.0f}'] for n,r in rows],
                   [239,80,86,104],align=(1,2,3),row=21)
        self.para("Single runs with concurrent work. CPU includes library threads. External calls include startup and exclude data preparation, conversion and scoring. Native stages exclude interpreter startup. Environments differ. Inspect results/chromosome/resources.json and results/callers/resources.json before reproducing timings.")
        self.h("Size a family batch before scheduling the study")
        self.para("For M markers, N people in a job, B decoded together and K components, native projection uses 2MN bytes for mapped GT and 16MN for calls and confidence. Its float32 forward array alone needs 8 × M × B × K bytes. The HMM scales approximately as MNK. Frequency training repeats genotype passes per K, start and iteration.")
        self.para("At 500,000 markers, 64 people, B = 16 and K = 4, these mapped files occupy about 549 MiB and the forward array about 244 MiB. Allow extra space for frequency arrays, working copies, VCFs, logs and the filesystem cache. Set private TMPDIR and measure peak RSS at two batch sizes before expanding.")
        self.para("Here phase/phased.vcf used 14.9 MiB, orientation.tsv 52.1 MiB, labeled FLARE calls.tsv.gz 11.2 MiB and scores.tsv 36 KiB. A 500,000 × 64 batch has 32 million long-table rows. Keep families intact, recycle scratch after validation and monitor sparse-factor fill for large GRM components. A dense covariance alone would require 8N² bytes for N children.")
        self.end()

    def assort(self):
        self.start("Forward simulation   /   1 of 3", "Joint assortment over 20 generations",
                   "The founder population at G0 is already mixed. The 20-generation experiment starts there. It omits selection into the first mixed couples from single-source populations.")
        self.h("1   Start from extended ancestry tracts")
        self.para("In each of 384 independent populations draw 4,096 founders. Draw q from Beta(1.2, 1.2) per person. Each of eight 100 cM chromosome copies is entirely A with probability q and B otherwise. Each of four chromosome pairs carries 32 equally weighted midpoint loci. Independent background alleles b have probability 0.5 in both sources. The following coefficients are simulation inputs in raw units.")
        self.para("With L = 128, sum ancestry indicators a and b over both homologs. Define X = Σa/(2L), U = (Σb − L)/√(L/2) and G = β(X − 0.5) + hU. Usually β = 2 and h = 1. Define Y = G + 2(midparent X − 0.5) + shared noise + individual noise. The independent normal noises have SDs 0.6 and 0.7. For founders use own X and noise variance 0.85.")
        self.h("2   Pair adults and transmit both genetic labels")
        self.para("Split adults into two pools keeping siblings together. Start with random matches. In six sweeps pair couples randomly and resample the two possible pairings with weights exp(−D/2). D sums wₓ(ΔX)²/Var(X) + wᵧ(ΔY)²/Var(Y) over the proposed couples. Set wₓ to 0 or 0.9 and wᵧ to 0 or 0.8. Spouse correlations emerge from the matches.")
        self.para("Every couple has two offspring. Start each gamete on a random homolog per chromosome. Draw successive crossover spacings with exponential mean one Morgan. Keep exact ancestry changes and copy the background alleles with the same crossovers. Offspring replace their parents. No migration, mutation or differential fertility enters.")
        self.para("The source-null run sets β = 0, h = 1. The complete direct null sets β = h = 0 but keeps the parental environment. The two nulls distinguish tagging of transmitted background alleles from residual confounding.")
        self.h("3   Reproduce both runs from examples/wfadmix")
        self.code(r"""export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python run.py equilibrium --families 2048 --generations 20 --window 4 \
  --reps 384 --workers 7 --seed 98147 --out runs/equilibrium
python run.py equilibrium --families 4096 --generations 20 --window 4 \
  --reps 128 --workers 3 --seed 21899 --scenarios both --out runs/check""")
        self.para("Read settings.json, trajectories.tsv, convergence.tsv and summary.tsv. On the same Mac, the first run took 66.2 s wall, 415.0 s CPU and 546.5 MiB peak including Numba compilation. The larger joint replication took 22.1 s wall and 607.9 MiB.",size=9.5,lead=13.5)
        self.end()

    def trajectory(self):
        self.start("Forward simulation   /   2 of 3", "Check how much ancestry still changes",
                   "Under combined assortment, continuous ancestry tracts averaged 9.90 cM by generation 20. The marker grid alone would have suggested 13.23 cM. The population was still changing.")
        with (ROOT/"results/equilibrium/trajectories.tsv").open() as f:
            data=[r for r in csv.DictReader(f,delimiter="\t") if r["scenario"]=="both"]
        assert [int(r["generation"]) for r in data] == list(range(21))
        t=self.y
        self.box(M,t,L,189,LIGHT,5)
        for k,(name,fields,top) in enumerate([("Mean segment length, cM",["mean_tract_cm","marker_tract_cm"],100),
                                            ("Variance of ancestry fraction",["var_x"],.10)]):
            x=M+14+k*251
            self.label(x,t+20,name,"Bold",9.9,NAVY)
            xx=x+30
            for j in range(5):
                yy=t+38+j*25
                self.line(xx,yy,xx+189,yy,EDGE,.6)
                self.label(xx-6,yy+3,f"{top*(4-j)/4:.3f}" if k else str((4-j)*25),"Sans",7.6,SUB,"right")
                self.label(xx+189*j/4,t+152,str(j*5),"Sans",8.0,SUB,"center")
            for key,col in zip(fields,[TEAL,GOLD]):
                points=[(xx+189*i/20,t+138-float(r[key])/top*100) for i,r in enumerate(data)]
                for a,b in zip(points,points[1:]):
                    self.line(*a,*b,col,1.8)
                for a,b in points[::5]:
                    self.box(a-2.2,b-2.2,4.4,4.4,col,2)
            if k:
                self.label(x+123,t+175,"Birth generation","Bold",8.35,SUB,"center")
            else:
                self.label(x+12,t+175,"●  Continuous paths","Bold",8.35,TEAL)
                self.label(x+123,t+175,"●  Marker proxy","Bold",8.35,GOLD)
        self.y+=203
        self.table(["Cohort","Tract cM","Var(X)","Corr(X,U)","Gamete var.","Slope, SD"],
            [[r["generation"],f'{float(r["mean_tract_cm"]):.2f}',f'{float(r["var_x"]):.5f}',
              f'{float(r["corr_x_background"]):.3f}',f'{float(r["segregation_variance"]):.6f}',
              f'{float(r["transmission_target"])/sqrt(float(r["var_y"])):.3f}'] for r in [data[i] for i in (1,5,10,15,20)]],
              [65,82,85,88,106,83],align=(1,2,3,4,5),row=20,emph=(4,))
        self.para("Continuous paths count one tract per chromosome plus each change. Variance and slope refer to parents producing that cohort. Average population ratios with equal parent weights, then divide by the square root of mean offspring variance for the cohort.")
        self.h("Did the last four generations approximate equilibrium?")
        self.para("Compare means in generations 17–20 against 13–16 and 9–12 within each population. Require absolute mean change plus a Bonferroni-adjusted confidence half-width inside each margin. Examples are 3% for tract length and ancestry variance, 0.015 for spouse correlations and 0.12 for the raw slope. See docs/equilibrium.md for all 154 checks.")
        self.note("Only 9 of 26 joint checks passed", "Mean ancestry and diversity were stable. Spouse correlations and the transmission slope passed only the closer comparison. Mean tract length fell about 21% and ancestry variance about 29% even against generations 13–16. Both failed both comparisons.",True)
        self.end()

    def outcomes(self):
        self.start("Forward simulation   /   3 of 3", "Distinguish mate choice from enrollment",
                   "In generation 20, joint assortment gave 1.302 SD per full fraction against a transmission target of 1.299 SD. Selecting children on phenotype and ancestry reduced this estimate to 0.874 SD.")
        self.h("Use one final study cohort per population")
        self.para("Randomly observe trios, duos and parentless siblings with probabilities 0.30, 0.30 and 0.40. In a paired enrollment arm keep each child with log odds 0.5 + 2(X − 0.5) + 0.65(Y − mean Y). This retained 59.8% of children. Parentless singletons no longer contributed.")
        with (ROOT/"results/equilibrium/summary.tsv").open() as f:
            res={r["scenario"]:r for r in csv.DictReader(f,delimiter="\t") if r["method"]=="pooled"}
        rownames=[("random","Random"),("ancestry","Ancestry"),("phenotype","Phenotype"),("both","Joint"),("enrolled","Joint + enrollment"),("source_null","Joint, β = 0"),("null","Joint, β = h = 0")]
        rows=[]
        scales=generation_scales()
        for key, name in rownames:
            r=res[key]
            rows.append([name]+[f'{float(r[z])/scales[key]:.3f}' for z in ["transmission_target","marginal","mean","mcse"]]+[f'{float(r["coverage"]):.1%}'])
        self.table(["Mating / observation","Target","Marginal","Pooled","MCSE","Coverage"],rows,[140,65,78,75,66,85],align=(1,2,3,4,5),emph=(3,4),row=22)
        self.para("Divide slopes and Monte Carlo SEs by the square root of mean offspring variance over 384 populations per scenario. Both joint arms use the same pre-enrollment SD of 1.589. Coverage tests 95% intervals against the original target. Marginal fits ignore families.")
        self.h("Compute the target before observing the children")
        self.para("Let Δa and Δb be each parent’s homolog differences. K has entries exp(−2d) at distance d Morgans on the same chromosome and zero across chromosomes. V measures the variance in transmitted ancestry. C is its covariance with transmitted genetic value.")
        self.code("""V = Δa′KΔa / (16L²)         C = βV + h Δa′KΔb / [8L√(L/2)]
transmission target = Σ wC / Σ wV""",9.4)
        self.para("Count both parents twice for trios, the observed parent twice for duos and both once for sibling differences. Assortment can link source and background even at β = 0. A nonzero transmission slope in that row need not mean the estimator is biased.")
        self.note("Independent replication at the same horizon", "Across 128 populations with 4,096 couples, joint mating gave 1.283 SD against 1.294 and enrollment gave 0.881. Tracts averaged 9.91 cM. Again 9 of 26 checks passed. These models isolate inheritance and recruitment with no ancestry measurement error.")
        self.end()

    def cloud(self):
        self.start("All of Us   /   1 of 4", "Rehearse the v9 workflow offline",
                   "Use the GRDR release fixture to test data intake, relationship inference and the sparse fit before accessing a controlled workspace. Everything on this page uses synthetic data.")
        self.h("Install the command-line dependencies")
        self.para("Start in examples/wfadmix after page 2. Put bcftools, PLINK 2 and native KING on PATH. The tested versions were bcftools 1.22, PLINK 2.0.0-b.1.4 and KING 2.3.2. The driver reuses v9_height.py and king_batches.py from the sibling rdr_aou example.")
        self.code(r"""F=runs/grdr
python scripts/workbench_v9_fixture.py --out "$F"
awk 'BEGIN {print "ID1 ID2 PropIBD"} NR>1 {print $1,$2,$4}' \
  "$F/relationships_truth.tsv" > "$F/relatives.seg"
OMOP_ROWS="$F/clinical.tsv" N_PCS=2 TRAIN_PEOPLE=60 K_GRID="1 2" \
  KING_BATCH_SIZE=32 BATCH_PEOPLE=28 GRM="$F/relatives.seg" \
  bash scripts/workbench_pipeline.sh v9 "$F/release" "$F/maps.zip" runs/mock-v9 --scale_phen
cat runs/mock-v9/king/relationships.kin_qc.json
cat runs/mock-v9/roster/pedigree.json
cat runs/mock-v9/grm.json""")
        self.para("Here OMOP_ROWS supplies simulated clinical query output. Only this rehearsal uses a truth file for the GRM. The fixture adds unrelated training genomes to the synthetic GRDR families and tests chromosome shards whose filenames sort in the wrong genomic order.")
        self.h("Compare against the archived aggregate checks")
        self.table(["Stage", "Expected result"],[
            ["Genomic intake","23 shards, 22 autosomes, 13,200 SNPs"],
            ["Discovery and target","60 discovery genomes, 144 family candidates"],
            ["KING, five batches","96 parent–child pairs and 60 full-sibling pairs"],
            ["Pedigree phasing","765,600 dosage checks in three analysis batches"],
            ["Trait analysis","46 children in 23 families, 8 trio, 8 duo, 30 sibling rows"],
            ["Sparse GRM","44 cross-family edges in 12 connected components"]], [157,352], row=23)
        self.note("A deliberate failure of source transfer", "Two distinct donor profiles were added to families with no matching two-source history. The projected contrast had residual sum of squares 0.00483. Both random-effect variances reached zero. This run tests the software path. Its ancestry slope has no useful biological interpretation.", True)
        self.para("For another trait in a new cohort, use the page 2 run command with your own --phenofile, --phen and --covar. Keep all participant files inside the authorized workspace.", size=9.6, lead=13.5)
        self.end()

    def pilot(self):
        self.start("All of Us   /   2 of 4", "Run a Controlled Tier pilot",
                   "These steps target adult height in the All of Us v9 Controlled Tier. They are a protocol for an authorized workspace. No live cohort query or participant analysis was run for this release.")
        self.h("1   Confirm access, versions and private storage")
        self.para("On an approved VM, install the tools on pages 2 and 22. Mount gs://vwb-aou-datasets-controlled/v9/ read-only. Use the "+ref("dictionary","v9 data dictionary")+" to check the Controlled Tier dataset wb-silky-artichoke-2408.C2025Q4R6. Stage the "+ref("map","GRCh38 PLINK map archive")+" and record its checksum. Replace the paths and billing project below.")
        self.code("""set -euo pipefail
umask 077
python -m pip install google-cloud-bigquery
export RELEASE=/mounted/controlled/v9
export MAP_ZIP=/workspace/resources/plink.GRCh38.map.zip
export GOOGLE_PROJECT=YOUR_WORKSPACE_BILLING_PROJECT
export TMPDIR=/workspace/private/scratch
mkdir -p "$TMPDIR"
out=/workspace/private/height-admix-pilot
unset OMOP_ROWS GRM LAI
aux="$RELEASE/wgs/short_read/snpindel/aux"
test -s "$aux/qc/flagged_samples.tsv"
test -s "$aux/relatedness/samples_relatedness.tsv"
test -s "$aux/ancestry/ancestry_preds.tsv"
test -s "$RELEASE/known_issues/v9_known_issue_8_wgs.txt"
test -d "$aux/phasing"
test -d "$RELEASE/microarray/plink"
test -s "$MAP_ZIP" """)
        self.h("2   Limit the first run to intact groups")
        self.code(r"""PILOT_MAX_PEOPLE=1000 PILOT_SEED=20261203 TRAIN_PEOPLE=192 \
  K_GRID="1 2 3 4" BATCH_PEOPLE=64 DECODE_PEOPLE=16 \
  bash scripts/workbench_pipeline.sh v9 "$RELEASE" "$MAP_ZIP" "$out" --scale_phen""")
        self.para("The adapter excludes flagged genomes and "+ref("issue","v9 issue 8 samples")+". It takes endpoints with PC-Relate kinship ≥ 0.15, checks VCF availability and samples intact groups connected at 0.10 before inspecting outcomes. The cap includes unphenotyped relatives. Discovery people are additional. The initial scans still read genome-wide release resources.")
        self.h("3   Verify the height definition")
        self.para("Check v9/audit.json and SQL for first height at age ≥18 through 1 January 2025, measurement 3036277, source 903133, unit 8582, range 100–250. Require age, sex and ten PCs for outcomes. Parents need no outcome. --phenofile and --phen change the fit within this screen. --covar replaces age and male. See page 2 for other cohorts.")
        self.end()

    def full(self):
        self.start("All of Us   /   3 of 4", "Audit the pilot before scaling",
                   "Keep the run directory private. Check which families contribute, what the ancestry labels mean and how much inherited variation remains. A completed job alone cannot answer those questions.")
        self.h("4   Verify relationships and marker support")
        self.para("The driver intersects phased WGS with the GRCh38 array scaffold, thinning to at least 50 kb spacing. Inspect FILTER and genotype quality. The v9 default accepts PASS and dot. Set ALLOW_DOT=0 for PASS only. Check long-range LD, per-chromosome gaps and imputed genotype concordance.")
        self.para("PLINK keeps markers with MAF ≥ 0.05 and missingness ≤ 0.01 for KING. Check king/relationships.kin_qc.json and roster/pedigree.json. Require kinship in [0.177, 0.354) and consistent parent–child or full-sibling evidence. Use a 15–60 year age gap for parent direction. Biological role stays unknown. Review exclusions.")
        self.h("5   Inspect each handoff")
        self.table(["Private record", "Checks before interpreting the next stage"],[
            ["first_degree.json", "Unique people by All of Us group across KING PO / FS pairs"],
            ["retained_first_degree.json", "Same summary for genotyped relatives in the family roster"],
            ["grid/span.json", "All autosomes, adequate SNP density and map span"],
            ["model/diagnostics.json", "K, restarts, source profiles and held-out fit"],
            ["batches/*/qc/", "≥90% of count, bp and cM span per chromosome"],
            ["batches/*/phase/", "Dosage, unresolved origin and anchor disagreements"],
            ["diagnostics.json", "Same model and settings, masks and exclusions"],
            ["estimates.json", "Pooled and design-specific status, rank and uncertainty"]], [166,343], row=20, size=9.0)
        self.para("A child incompatibility rate above 0.5% stops the run. Inspect IDs and alleles. Mask parents and test origin predictions. For unique people, check ancestry_pred_other and missing labels as in docs/ancestry_composition.md.")
        self.h("6   Expand in a fresh directory after validation")
        self.code(r"""unset PILOT_MAX_PEOPLE PILOT_SEED
GRM=/workspace/private/relatedness/relatives.seg SPARSE_THRESH=.05 \
  TRAIN_PEOPLE=192 K_GRID="1 2 3 4" BATCH_PEOPLE=64 DECODE_PEOPLE=16 \
  bash scripts/workbench_pipeline.sh v9 "$RELEASE" "$MAP_ZIP" \
    /workspace/private/height-admix-v9 --scale_phen""")
        self.para("Supply the checked relationship table on page 9. The release kinship screen is incomplete. GRM permits weaker edges across families. Compare grm.json with estimates.json. Check file descriptor limits, peak memory and private disk.")
        self.end()

    def calibrate(self):
        self.start("All of Us   /   4 of 4", "Validate an inferred reference panel",
                   "A pilot with unknown sources can also use a haplotype copying model. Keep discovery donors apart from both calibration genomes and all analysis families. Work inside the Controlled Tier.")
        self.h("A   Prepare and screen a candidate reference")
        self.para("Before discovery, reserve an independent calibration sample with realistic mosaics. Check duplicates and relatedness across the three sets. On the pilot discovery grid create a complete phased calibration.vcf with matching chromosome order, REF, ALT and coordinates. The pilot driver does not select this extra sample for you.")
        self.code(r"""d=/workspace/private/anon
mkdir -p "$d"
grid="$out/grid"
pgs.py --transmission learn-panel --model "$out/model/model.npz" \
  --vcf "$grid/phased.vcf" --unrelated "$grid/unrelated.txt" \
  --map "$grid/map.tsv" --min-membership .60 --min-donors 10 --out "$d/panel"
cat "$d/panel/diagnostics.json" """)
        self.para("Holding fitted frequencies fixed, the exporter estimates memberships in 35 EM updates. A minimum of ten donors per component is a software check. Inspect component counts and transfer, vary the threshold and stop if groups cannot be distinguished.")
        self.h("B   Estimate FLARE parameters once")
        self.code(r"""export PANEL="$d/panel/reference.vcf.gz" DONORS="$d/panel/reference.tsv"
export FLARE_JAR=/workspace/resources/flare.jar
awk 'NR>1 {print $1, ".", $3, $2}' "$grid/map.tsv" > "$d/analysis.map"
java -Xmx4g -jar "$FLARE_JAR" gt="$d/calibration.vcf" ref="$PANEL" \
  ref-panel="$DONORS" map="$d/analysis.map" out="$d/cal" gen=8 em=true \
  probs=true min-maf=0 min-mac=0 nthreads=1 seed=2418
pgs.py --transmission lai convert --input "$d/cal.anc.vcf.gz" \
  --phased "$d/calibration.vcf" --out "$d/cal.calls.tsv.gz" """)
        self.h("C   Freeze the model and compare the same families")
        self.code(r"""export FLARE_MODEL="$d/cal.model" SOURCES="$(cat "$d/panel/sources.txt")"
LAI=flare PILOT_MAX_PEOPLE=1000 PILOT_SEED=20261203 BATCH_PEOPLE=64 \
  bash scripts/workbench_pipeline.sh v9 "$RELEASE" "$MAP_ZIP" "$d/flare-pilot" --scale_phen""")
        self.para("Check model names, copying matrix, implied tract lengths and mixture before C. The driver disables per-batch EM. Match masks, families, baseline and covariates to the original pilot. Compare transmitted-call conflicts, exclusions and scores by chromosome. Record model, donor and jar hashes. See docs/panel.md for the generic VCF alternative.",size=9.45,lead=13.5)
        self.end()

    def pc_checks(self):
        self.start("Diagnostics   /   Alternative exposures", "Check what a PC transmits",
                   "A projected principal component (PC) is an allele score. Related people can transmit different PC values even when their source fractions coincide.")
        self.h("Repeat the known-path example on page 3")
        self.code(r"""pgs.py --transmission pc --pedigree toy/pedigree.txt --vcf toy/prepared/phased.vcf \
  --loadings examples/pc/loadings.tsv --pc PC1 \
  --orientation toy/truth/orientation.tsv --ancestry toy/truth/scores.tsv \
  --source A --phenofile toy/phenotype.txt --phen height --scale_phen \
  --out toy/pc
cat toy/pc/pc.json""")
        self.para("Use fixed loadings from unrelated discovery samples. Match chrom, pos, ref, alt, effect allele a1, its frequency p and the chosen PC column. Use --map in place of --orientation to compute parental origin. Keep the same phased copy order throughout.")
        self.h("Compare transmission contrasts before fitting outcomes")
        self.para("In transmission_variation, squared alignment is (Σ D<sub>PC</sub> D<sub>A</sub>)² / (Σ D<sub>PC</sub>² Σ D<sub>A</sub>²). The last column gives the share of PC contrast sum of squares from families where every absolute A contrast is at most 0.01. Both diagnostics use raw contrasts before adjustment or phenotype selection.")
        self.table(["Design", "Families", "Children", "Squared alignment", "PC share"],[
            ["Trios","16","20","0.963","0.72%"],
            ["Duos","16","20","0.934","0.18%"],
            ["Siblings","16","48","0.976","0.00%"],
            ["Pooled","48","88","0.966","0.33%"]],[103,77,78,151,100],align=(1,2,3,4),emph=(3,),row=21)
        self.para("The child estimate is 1.087 SD per PC1 unit (SE 0.332). A small realized transmission difference can occur in a mixed family. Check single-source simulations separately. Within-source alleles may tag trait effects even when ancestry transmission is zero.")
        self.h("Independent checks")
        self.para("Use python run.py compare-pgs (docs/pc.md) to check ordinary PGS scoring. All 60 transmitted scores agreed within 10⁻¹⁵ here. Use --parent-phenofile and --parent-phen for a parental outcome measured before the child could affect it. If transmission predicts that outcome, examine phase, selection and residual family structure.")
        self.note("Interpretation", "High correlation across individuals does not establish equivalence within families. Keep PC results in their own score units. A negative control can reveal problems but cannot prove causal identification.")
        self.end()

    def report(self):
        self.start("Reference   /   Interpretation and checks", "Decide what can be reported",
                   "The result is an association with inherited variation within informative families. It cannot establish an intrinsic difference between populations or assign a social identity.")
        self.h("Describe the design and the available variation")
        self.para("List the build, map, callable span, donor definitions, validation splits, selected K, baseline, algorithms, versions and masks. Count eligible and excluded families by design. Report residual contrast sums of squares and ranges alongside the coefficient, SE, covariance and interval method. Repeat for alternative discovery panels and phase rates.")
        self.h("Example language for simulated outcomes")
        self.note("Chromosome 22 with switch errors and an inferred donor panel", "Among 225 children in 150 simulated families the joint A-for-C slope was 1.72 phenotype SDs per full substitution at fixed B (family SE 0.23, 95% interval 1.27 to 2.17). The nominal interval conditions on the inferred tracts. A full replacement extrapolates beyond typical within-family differences.")

        self.h("Stop or repeat when a check fails")
        self.para("<b>Source split or rank failure.</b> Examine near-constant transmissions, the omitted component and residual variation. Align models on common allele frequencies. Report an unidentified axis as unavailable. Avoid treating the "+ref("lai","ancestry-selected v9 LAI release")+" as the sampling frame when studying single-source families.")
        self.para("<b>Unexpected phase or ancestry disagreement.</b> Reconcile IDs, build, REF/ALT, map and copy order. Keep the corrected VCF and its orientation evidence together. Reproject if a file or its checksum changes. Vary the marker grid, confidence and posterior cutoffs on matched families.")
        self.para("<b>Design disagreement.</b> Examine recruitment, sibling effects, silent sample loss and family relatedness. State the baseline, units, supported source count, covariates, uncertainty method and sensitivity to alternative settings. Distinguish model-based uncertainty from variation across phasing and ancestry fits.")
        self.note("Disclosure review for All of Us", "Keep all participant-derived files inside the workspace. Review any proposed summaries under the "+ref("policy","Data and Statistics Dissemination Policy")+". Suppress direct and derivable counts from 1 through 20, including counts recoverable by subtraction.", True)
        self.h("Methods and reproducibility")
        self.para(ref("guan","Guan et al. on observed transmissions")+"   •   "+ref("wang","Wang et al. on family ancestry estimates")+"   •   "+ref("veller","Veller et al. on weighting")+". The examples/wfadmix directory contains the code, extended methods in docs/ and aggregate checks in results/. Rebuild both documents with scripts/build_guide.py.", size=9.35, lead=13.6)
        self.end()


    def gnomix(self):
        self.start("Chromosome 22   /   4 of 6", "Train Gnomix once and reuse it",
                   "Gnomix predicts ancestry per copy in windows. With the model fixed, a second batch took about five seconds to predict here. Test how the window boundaries affect transmission scores.")
        self.h("Use separate software and data directories")
        self.para("Follow docs/gnomix.md for the pinned "+ref("gnomixcode","Gnomix checkout")+", Python 3.11 environment and dependency versions. Use the authors’ academic research terms. Set g to that directory and py to its environment’s Python. Keep SNIPar on PATH. The launcher checks the reference, target and SNP grids before training.")
        self.code(r"""g="$d/gnomix"
py="$g/env/bin/python"
"$py" scripts/run_gnomix.py --gnomix "$g/upstream" --root "$r" --out "$g/labeled"
pgs.py --transmission learn-panel --model "$r/model/model.npz" \
  --vcf "$r/discovery.vcf.gz" --map "$r/map.tsv" --out "$g/panel"
"$py" scripts/run_gnomix.py --gnomix "$g/upstream" --root "$r" \
  --panel "$g/panel" --out "$g/inferred" """)
        self.para("Each fit uses an 80/20 split for base classifiers and smoothing, then retrains the base classifiers on both sets. Training mosaics use generations 0, 2, 4, 6, 8, 12, 16 and 20. The logistic classifiers and XGBoost smoother use 375 windows of 27 SNPs, with 47 in the last. No extra probability calibration was applied.")
        self.h("Convert the switched, labeled example")
        self.code(r"""q="$g/labeled/switch"
pgs.py --transmission lai gnomix --prefix "$q/query_results" --manifest "$q/run.json" \
  --phased "$r/switch/phase/phased.vcf" --out "$q/calls.tsv.gz"
python run.py chromosome audit --out "$r" --condition switch --label gnomix \
  --calls "$q/calls.tsv.gz" --sources A B C""")
        self.para("Conversion checks SHA-256 digests of the query and both window files. It checks the .msp intervals and labels against .fb probabilities, then repeats each call across exactly its constituent sites. Replay clean and inferred as in docs/gnomix.md. Use C2 C3 C1 only for the simulated alignment in this run.")
        self.note("Preserve the parental order", "Gnofix can change which haplotype is first. We disabled that option and reject rephased manifests. An independent Gnofix test would require remapping origin evidence to the new copies or repeating pedigree orientation and ancestry inference on a common order.",True)
        self.end()


class WorkflowSVG:
    """Reuse the release diagram as an accessible vector image in the HTML manual."""
    def __init__(self, path):
        self.y = 0
        self.items = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{M-4} -4 {L+8:.2f} 401"'
            ' role="img" aria-labelledby="title explanation" font-family="DejaVu Sans, Arial, sans-serif">',
            '<title id="title">From phased genotypes to within-family admixture estimates</title>',
            '<desc id="explanation">Train common components on unrelated genotypes and orient '
            'child copies using relatives. Infer ancestry along the corrected haplotypes, '
            'then fit transmission contrasts jointly across family designs.</desc>',
        ]
        Guide.flow(self)
        path.write_text("\n".join(self.items+["</svg>\n"]), encoding="utf-8")

    def box(self, x, y, w, h, fill, r):
        self.items.append(f'<rect x="{x:.2f}" y="{y}" width="{w:.2f}" height="{h}" rx="{r}" fill="{fill}"/>')

    def label(self, x, y, text, font, size, col, align, limit):
        weight = 700 if font == "Bold" else 400
        self.items.append(f'<text x="{x:.2f}" y="{y}" font-size="{size}" fill="{col}" '
                          f'font-weight="{weight}" text-anchor="middle">{escape(text)}</text>')

    def arrow(self, x, top, bottom):
        self.items.append(f'<path d="M{x:.2f},{top} V{bottom-1} l-3.2,-4 m3.2,4 l3.2,-4" '
                          f'stroke="{SUB}" stroke-width="1.1" fill="none"/>')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=ROOT/"docs")
    ap.add_argument("--fonts", type=Path, help="Directory containing DejaVu fonts from matplotlib")
    args = ap.parse_args()
    fonts(args.fonts)
    args.out.mkdir(parents=True, exist_ok=True)
    WorkflowSVG(args.out / "WFAdmix-workflow.svg")
    for single, suffix in [(True, "release-note"), (False, "guide")]:
        g = Guide(args.out / f"WFAdmix-{suffix}.pdf", single)
        g.cover()
        if not single:
            for write in (g.quick, g.files, g.phase, g.learn, g.choice, g.models, g.inference, g.grm,
                          g.bridge, g.native, g.acquire, g.generate, g.external, g.gnomix, g.compare, g.contrast,
                          g.resources, g.assort, g.trajectory, g.outcomes, g.cloud, g.pilot, g.full,
                          g.calibrate, g.pc_checks, g.report):
                write()
        g.c.save()


if __name__ == "__main__":
    main()
