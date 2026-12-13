"""Build both release PDFs from the example directory. Requires reportlab and matplotlib fonts."""
import argparse
import csv
import json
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
        self.label(M, 808, "DEVELOPMENT BRANCH    /    13 DEC 2026", "Bold", 7.8, SUB)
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
        def block(x, w, y, color, head, sub, tone):
            self.box(x, y, w, 52, color, 5)
            self.label(x+w/2, y+20, head, "Bold", 10.5, tone, "center", w-14)
            self.label(x+w/2, y+37, sub, "Sans", 8.7, WHITE if color==NAVY else INK, "center", w-12)
        t = self.y
        half = (L-15)/2
        block(M, L, t, LIGHT, "Statistically phased VCFs  •  unknown ancestry",
              "Autosomal genotypes, genetic map, family links, phenotype and covariates", NAVY)
        for x in (M+half/2, W-M-half/2):
            self.arrow(x, t+52, t+68)
        block(M, half, t+68, SKY, "1   Learn shared sources", "Compare source counts K in unrelated people", BLUE)
        block(W-M-half, half, t+68, MINT, "2   Phase by pedigree", "Infer which copy came from each typed parent", TEAL)
        for x in (M+half/2, W-M-half/2):
            self.arrow(x, t+120, t+136)
        block(M, L, t+136, LIGHT, "3   Infer local ancestry on the oriented haplotypes",
              "Allow one source across both copies or a mosaic  ·  retain origin probabilities", NAVY)
        self.arrow(W/2, t+188, t+204)
        block(M, L, t+204, LIGHT, "4   Build one contrast per eligible child and source axis",
              "Trio deviation  ·  observed-parent transmission  ·  full-sibling difference", NAVY)
        self.arrow(W/2, t+256, t+272)
        block(M, L, t+272, NAVY, "5   Estimate within-family associations and intervals",
              "Fit K − 1 substitutions jointly  ·  cluster by family or include SNIPar’s sparse GRM", WHITE)
        self.y += 342

    def cover(self):
        s = read("statistical/report.json")["oriented"]["pooled"]
        self.start("Release note   /   Quantitative traits", "Within-family admixture in SNIPar",
                   "How does a trait vary when a child inherits more of one ancestry component in place of another? The snipar-admix command follows that comparison from phased genotypes to a family-based estimate.")
        self.flow()
        self.h("A worked example with unknown sources")
        self.para(f"Beagle statistically phased 48 simulated families. The ancestry model selected two components using 60 separate, unlabeled donors. The pooled estimate was <b>{s['estimate']:.3f} cm per 10 percentage points</b> of A replacing B (95% interval 0.345 to 1.622). The generating value was 1 cm. After coverage checks, {s['children']} children from {s['families']} families contributed.")
        self.para("A three-source example retains people with a single source. With partner choice based on both ancestry and phenotype, a separate simulation gave a mean slope of 1.945 against a target of 1.964. Selective enrollment lowered the slope to 1.618 in synthetic outcome units per full substitution.")
        self.note("Scope of this release", "All results are synthetic. The companion guide includes an All of Us v9 pilot protocol. Component labels describe a fitted model and require separate validation. If only one source is supported, the pipeline stops before regression.")
        self.end()

    def quick(self):
        self.start("Getting started   /   01", "Run the pipeline on synthetic families",
                   "Use a checkout of SNIPar’s development/audit-performance branch. Run the installation from its root in a clean Python environment. The worked runs used Python 3.12.")
        self.h("Install once and run a first analysis")
        self.code("""python -m pip install .
cd examples/wfadmix
snipar-admix --help
bash scripts/workbench_pipeline.sh demo runs/demo
cat runs/demo/estimates.json""")
        self.para("The driver generates two synthetic chromosomes, 60 anonymous training donors and 48 target families. It injects copy swaps, screens pedigrees, trains one model and processes three family batches. It joins the scores before fitting. Each new run needs a fresh directory.")
        self.h("Check the handoffs")
        self.table(["Under runs/demo/", "Expected result in this example"], [
            ["plan.json", "Three batches with intact family membership"],
            ["model/diagnostics.json", "Two components selected from K = 1, 2, 3, 4"],
            ["batches/00001/phase/", "Corrected phased.vcf, orientation.tsv and phase.json"],
            ["scores.tsv", "One row per child, including coverage fields"],
            ["estimates.json", "Pooled slope 9.308 per full fraction, SE 2.902"],
            ["COMPLETE", "All requested stages finished successfully"]], [171,338], row=23)
        self.para("The slope is 0.931 cm per 10 percentage points (95% interval 0.347 to 1.515). This quick run starts with deliberately switched phase. The next example estimates the starting phase from unphased genotypes.")
        self.h("Where to go next")
        for pg, desc in [(3,"Recreate a statistical phasing run"),(4,"Trace parental origin and learn sources"),(6,"Run and audit the three-source example"),(8,"Interpret the regressions and sparse GRM"),(10,"Separate mate choice from enrollment"),(11,"Implement the All of Us pilot"),(14,"Review failure modes and reporting")]:
            self.label(M+1, self.y+10, f"{pg:02d}", "Bold", 9.2, TEAL)
            self.label(M+30, self.y+10, desc, "Sans", 9.4, NAVY)
            self.c.linkRect("", "p"+str(pg), (M,H-self.y-14,W-M,H-self.y+2), relative=0, thickness=0)
            self.y += 17
        self.end()

    def beagle(self):
        self.start("Worked example A   /   Statistical phase", "Start with an unphased simulation",
                   "This run removes all phase from known genotypes and estimates it again with Beagle 5.5. For a study with a statistically phased VCF, start at pedigree checks on page 4.")
        self.h("Create the starting VCF and run the whole analysis")
        self.para("Use Java and the "+ref("beagle","Beagle 5.5 release dated 27 February 2025")+". The jar is an external dependency. The script runs Beagle with seed 5931, one thread and a 1 GB Java heap. Run from examples/wfadmix.")
        self.code("""base=https://faculty.washington.edu/browning/beagle
jar=beagle.27Feb25.75f.jar
curl -fLO "$base/$jar"
python -m scripts.statistical_demo --beagle "$jar" --out runs/beagle
cat runs/beagle/report.json""")
        self.para("The script uses two chromosomes, 200 markers and 136 family members. It trains on 60 other simulated people with anonymized IDs, comparing K = 1 through 4. The analysis selects two sources. Only the audit uses the known founder labels to orient the sign.")
        self.h("What survived pedigree phasing?")
        s = read("statistical/report.json")
        self.table(["Check", "Result", "Denominator"], [
            ["Allele dosage preserved", "27,200 / 27,200", "All family genotypes"],
            ["Assigned at posterior ≥ 0.90", "3,457 / 3,777", "Typed-parent child heterozygotes"],
            ["Correct among assigned", f"{s['correct']:,} / {s['called']:,}", "Assigned heterozygotes (93.17%)"],
            ["Unresolved across all sites", "1,344 / 8,000", "All typed-parent child sites"]], [178,115,216], align=(1,), row=22, size=8.8)
        self.para("The phaser masked 78 conflicts with informative genotypes. Five children lacked enough observed-side coverage for a duo score. Two families then contributed sibling differences and one family dropped out.")
        self.h("How the order of operations affected this draw")
        self.table(["When was local ancestry called?", "Children", "Slope", "SE"], [
            [desc, str(s[key]["pooled"]["children"]), f'{s[key]["pooled"]["estimate"]:.3f}', f'{s[key]["pooled"]["se"]:.3f}']
            for desc,key in [("On the original statistical phase","statistical"),("After pedigree correction","oriented")]],
            [286,78,73,72], align=(1,2,3), emph=(1,), row=22)
        self.para("Units are cm per 10 percentage points of A replacing B. Both routes use genotype evidence for parental origin at scoring. This paired example cannot establish an improvement in accuracy. Compare the two estimate.json files under statistical/ and oriented/ on matched families.", size=9.5, lead=13.6)
        self.end()

    def phase(self):
        self.start("Method   /   02", "Identify the transmitting parent",
                   "Copy 1 in a statistical VCF can change parental origin along a chromosome. Infer the copy inherited from the observed parent before smoothing local ancestry along that copy.")
        self.h("Start from verified nuclear families")
        self.para("Use disjoint trios, duos and confirmed full siblings. Keep untyped parent IDs blank. Record the observed person as parent1 and use role1 = unknown unless independent evidence supports mother or father. A shared household alone cannot establish a full sibship.")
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
        model = read("learned/model.json")
        self.table(["K", "Held-out log likelihood", "Gap to best", "Paired SE", "Decision"],
                   [[k, f'{r["heldout_log_likelihood_per_allele"]:.6f}', f'{r["gap_to_best"]:.6f}', f'{r["paired_se"]:.6f}', d] for (k,r), d in zip(model["candidates"].items(), ["Outside 1 SE","Selected","Highest score"])],
                   [42,160,98,87,122], align=(1,2,3), emph=(1,), row=23)
        self.para("Example B uses 180 discovery people, with 36 people and 200 sites held out for prediction. Refit on the full discovery set, sort by mean membership and refine allele frequencies once using linked haplotype assignments. C1, C2 and C3 identify this model only.")
        self.h("2   Allow both mosaics and single-source genomes")
        self.para("For a mosaic, each haplotype starts with the individual mixture shrunk 25% toward equal weights. Over d Morgans the model redraws a source with probability 1 − exp(−gd), using g = 10 by default. Allele frequencies give the probability of the observed allele in each state.")
        self.para("The competing model assigns one source to both copies on every chromosome, with prior weight 0.2. The decoder combines evidence across chromosomes, averages state probabilities over the two models, then outputs the most likely label and support at each site. Inspect the separate single-source weight alongside the hard calls.")
        self.note("When the number of sources is uncertain", "Include K = 1 when a homogeneous sample is plausible. The driver writes NO_CONTRAST for one source. For a boundary optimum, expand the grid. Check agreement across restarts and independent discovery samples before naming or comparing components.", True)
        self.end()

    def three(self):
        self.start("Worked example B   /   Unknown sources", "Follow three sources end to end",
                   "This example simulates a phase error process with known truth, distinct from the Beagle run. The target sample includes 304 people in 120 families, including 55 single-source people.")
        self.h("Generate, learn and phase")
        self.code(r"""d=runs/steps
snipar-admix learn simulate --out "$d"
snipar-admix learn fit --vcf "$d/discovery.vcf.gz" --map "$d/map.tsv" \
  --unrelated "$d/unrelated.txt" --k 2 3 4 --out "$d/model"
cat "$d/model/diagnostics.json"
snipar-admix phase --families "$d/families.tsv" --vcf "$d/statistical.vcf.gz" \
  --map "$d/map.tsv" --switch-rate 1.2 --out "$d/phase" """)
        self.para("This simulation randomizes each chromosome’s starting order and injects 185 switches at a rate of 1.2 per Morgan. The phaser assigned 95,044 of 96,000 typed-parent child sites. Among those assignments, 99.96% matched truth. These counts include homozygous markers.")
        self.h("Project, score, fit and check against truth")
        self.code(r"""v="$d/phase/phased.vcf"
snipar-admix learn project --model "$d/model/model.npz" --vcf "$v" \
  --map "$d/map.tsv" --out "$d/calls.tsv.gz"
snipar-admix score --families "$d/families.tsv" --vcf "$v" \
  --map "$d/map.tsv" --phase-dir "$d/phase" --calls "$d/calls.tsv.gz" \
  --sources C1 C2 C3 --out "$d/score"
snipar-admix fit --scores "$d/score/scores.tsv" --axes C1 C2 \
  --baseline C3 --out "$d/estimates.json"
snipar-admix learn audit --out "$d"
cat "$d/audit.json" """)
        self.para("Only the audit uses the true labels. It aligns fitted frequency profiles to A, B and C, and compares learned and true tracts in the same 184 children. This shortcut runs the entire example with the same default seed of 817.")
        self.code("snipar-admix learn demo --out runs/learned")
        self.h("Height in cm per 10 percentage points replacing C")
        a = read("learned/audit.json")
        f = a["learned"]["pooled"]
        self.table(["Contrast", "Generating", "True tracts", "Learned", "SE", "95% interval"],
            [[label, f'{a["generating"][i]:.3f}', f'{a["oracle"]["pooled"]["beta"][i]:.3f}',f'{f["beta"][i]:.3f}', f'{f["se"][i]:.3f}', f'{f["lower"][i]:.3f} to {f["upper"][i]:.3f}'] for i,label in enumerate(["A for C","B for C"])],
            [78,81,81,76,60,133],align=(1,2,3,4,5), row=22)
        self.para("The interval for B includes zero. Even the true-tract estimate varies by sample. Use repeated simulations to evaluate bias.", size=9.6, lead=14)
        self.end()

    def audit(self):
        self.start("Validation   /   Local ancestry", "Check source count and tract quality",
                   "A good fit to global fractions can hide errors in copy order or tract boundaries. Check every level of the inference before interpreting transmission slopes.")
        self.h("Inspect the three-source audit")
        self.table(["Metric", "Observed", "What the audit measures"],[
            ["Haplotype accuracy", "94.76%", "Correct source per copy and marker"],
            ["Global fraction RMSE", "1.86 pp", "Equal marker weights across people and axes"],
            ["Single-source recovery", "54 / 55", "Every copy correct across both chromosomes"],
            ["Mosaics called constant", "0 / 249", "One hard label across both copies"],
            ["Label conflicts", "1,135 / 95,583", "Child label absent in observed parent"]], [145,91,273], row=23, size=8.8)
        self.para("The final row counts discrepancies before family coverage filtering. It can reflect errors in phase or ancestry calls. Never force agreement before counting them. The first simulation informed the learner’s shrinkage and refinement settings, so the next run checks a fresh draw.")
        self.h("Repeat with a second seed")
        self.code("""snipar-admix learn demo --seed 928 --out runs/independent
snipar-admix learn demo --seed 928 --k 3 --out runs/fixed3""")
        self.para("The first command selected <b>four components for three simulated sources</b>. The audit reports that one-to-one alignment failed. With K fixed at three, the second command gave 94.76% accuracy and slopes of 0.964 and −0.473 cm per 10 points. Real data lack this answer key. Check stability across samples, genomic regions and model choices before assigning names.")
        self.h("If a validated reference panel is available")
        self.para("Use "+ref("flare","FLARE")+" as a comparison on the same families and markers. Supply a complete reference VCF, a headerless sample-to-panel file and a fixed trained FLARE model. The driver calls FLARE on the corrected haplotypes and verifies genotype order during conversion. Substitute the actual source names in the order required.")
        self.code(r"""LAI=flare FLARE_JAR="$JAR" FLARE_MODEL="$MODEL" SOURCES="A B C" \
  bash scripts/workbench_pipeline.sh run "$PANEL_INPUT" runs/panel""")
        self.note("Keep the comparisons aligned", "Use identical families and intervals for each comparison. Inspect the per-copy support, tract length distribution and boundary accuracy under simulated truth. Changing the reference or rephasing the VCF requires aligned calls. See docs/local_ancestry.md for reference preparation.")
        self.end()

    def models(self):
        self.start("Estimation   /   04", "Turn transmissions into trait estimates",
                   "For each source, X is the child’s diploid fraction. P and Q are the parents’ diploid fractions. T is half the source fraction on the gamete transmitted by the observed parent.")
        self.h("Use a common scale across family designs")
        self.table(["Available relatives", "Contrast D", "Adjustment"], [
            ["Both parents", "X − (P + Q)/2", "Separate P and Q, intercept, covariates"],
            ["One typed parent", "T − P/2", "P, intercept, covariates"],
            ["Full siblings only", "X − family mean", "Center outcome and covariates too"],
            ["Isolated child", "None", "Exclude from the family fit"]], [138,124,247], row=26, size=9.1)
        self.para("<b>Trio.</b> With X = 0.45 and parents at 0.60 and 0.20, D = 0.05. Parental order can be uncertain.")
        self.para("<b>Duo.</b> A transmitted haplotype at 0.70 gives T = 0.35. With P = 0.60, the deviation is 0.35 − 0.30 = 0.05. The unobserved gamete enters the residual.")
        self.para("<b>Siblings.</b> Children at 0.45 and 0.35 have centered fractions of +0.05 and −0.05. An incomplete parental design falls back to sibling differences for the whole family when possible. Each child enters once.")
        self.h("Build scores on comparable genomic intervals")
        self.para("Weight each marker by its nearest interval between the first and last retained sites. Sum lengths across chromosomes. The default uses base pairs. With --weighting cm it uses genetic distance. Mask long gaps upstream.")
        self.para("An ancestry confidence filter applies across the whole family. For a duo, an uncertain parental slot is usable if both child labels agree. Otherwise the corresponding parent and gamete interval drops out together. Check the 95% coverage threshold and vary it alongside the 0.90 origin cutoff. The default ancestry confidence threshold is zero.")
        self.h("Read the fitted coefficients")
        self.para("Fit all K − 1 axes together with one omitted source. The fit shares slopes across designs, with separate controls and family-clustered SEs. Multiply slopes, SEs and interval limits by 0.1 for 10 percentage points. Use the covariance in estimates.json for differences between coefficients.")
        self.note("What identifies a slope?", "Single-source families with zero contrast provide no raw transmission variation. Check residual sums of squares and rank after adjustment. Comparison fits share children and cannot be combined as independent studies.")
        self.end()

    def grm(self):
        self.start("Estimation   /   05", "Account for related families",
                   "When relatives span nuclear families, use SNIPar’s sparse genetic relationship matrix (GRM) to model covariance across those families. Keep the family-only analysis for comparison.")
        self.h("Run a synthetic covariance example")
        self.code(r"""python scripts/grm_demo.py --families 2400 --out runs/grm
snipar-admix grm --scores runs/grm/scores.tsv --axes A B --baseline C \
  --covariates covariate --grm runs/grm/relatives.seg --sparse-thresh .05 \
  --out runs/grm/model.json
python scripts/grm_validate.py --out runs/grm/check.json""")
        self.para("Supply a whitespace table headed <b>ID1 ID2 PropIBD</b>. Each unordered pair appears once. Use the coefficient of relationship, approximately 0.5 for ordinary siblings. Double conventional kinship first. Supply both within-family and cross-family edges. The reader adds unit diagonals and retains off-diagonal values strictly above the threshold.")
        self.h("Fit the transformed mixed model")
        self.para("H leaves parental designs unchanged and forms orthonormal within-family differences for sibling blocks. Let R be the sparse GRM, S indicate common nuclear family and C contain nuisance controls. With X = H[D C] the analysis fits HY by generalized least squares.")
        self.code("""V = H (σ²g R + σ²f S + σ²e I) Hᵀ
b = (Xᵀ V⁻¹ X)⁻¹ Xᵀ V⁻¹ H Y""", 10)
        self.para("Restricted maximum likelihood uses SNIPar’s sparse solves. Compare model-based SEs to a sandwich over independent connected components of the family and GRM graph. The latter needs many separate components. Check omitted kernels, boundary variances and sensitivity to the edge cutoff.")
        self.table(["Per full fraction", "Generating", "Fitted", "Model SE", "Graph SE"],[
            ["A replacing C","0.900","1.067","0.214","0.216"],
            ["B replacing C","−0.700","−0.601","0.196","0.193"]], [144,100,80,91,94], align=(1,2,3,4), row=23)
        self.para("The 4,160 children in 2,400 families include 240 single-source families. In all, 410 families have zero raw contrast. The fit used 1,200 cross-family edges and 1,200 connected components.")
        self.note("Independent covariance check", "Across 250 draws of 240 families, model intervals covered 94.8% on both axes. Graph intervals covered 95.6% and 94.4%. Genomic variance reached zero in 23.6% of draws. These simulations use known fractions. The SEs omit phase and ancestry model uncertainty.")
        self.end()

    def assort(self):
        self.start("Simulation   /   Mate choice and selection", "Separate assortment from enrollment",
                   "These simulations use known transmissions. They isolate how choosing a partner on both ancestry and phenotype changes the target, and how selecting children can then distort the estimate.")
        self.h("Vary two dimensions of mate choice")
        self.para("Draw candidate partners with mixing proportions q and a phenotype P that includes a heritable tag, 2.5(q − 0.5) and noise. Accept a pair with probability exp[−½{(Δq/0.24)² + (ΔP/0.85)²}]. Omit either term for the single-factor controls. Matching occurs before meiosis. Enrollment, where used, depends on the child’s fraction and phenotype after transmission.")
        self.code(r"""snipar-admix simulate --families 1500 --reps 500 --seed 110003 \
  --scenarios match_random match_ancestry match_phenotype match_both \
  match_enrolled match_null --out runs/assortment""")
        with (ROOT/"results/assortment/summary.tsv").open() as stream:
            data = [r for r in csv.DictReader(stream,delimiter="\t") if r["method"]=="pooled" and r["score"]=="LAI"]
        with (ROOT/"results/assortment/diagnostics.tsv").open() as stream:
            ds = list(csv.DictReader(stream,delimiter="\t"))
        labels = ["Random","Ancestry","Phenotype","Both","Both + enrollment","Both, null"]
        rows = []
        for r, d, label in zip(data, ds, labels):
            assert r["scenario"]==d["scenario"]
            rows.append([label, *[f'{float(x):.3f}' for x in (d["spouse_ancestry"],d["spouse_phenotype"],r["direct_target"],r["mean"],r["mcse_mean"])], f'{float(r["coverage"]):.1%}'])
        self.table(["Mate choice","r(A)","r(P)","Target","Fit","MCSE","Coverage"],rows,[129,58,58,66,58,62,78], align=(1,2,3,4,5,6), emph=(3,4), row=22, size=8.8)
        self.para("r(A) and r(P) are spouse correlations in realized ancestry and phenotype. Slopes use outcome units per full A-for-B substitution. MCSE measures uncertainty in the mean fit. Coverage refers to nominal 95% intervals against the pre-enrollment transmission target.", size=9.4,lead=13.4)
        self.h("Why the target changes")
        self.para("Under joint assortment, inherited tags on the parental majority source change the formed-pair tract contrast from 2.000 to 1.921. Weighting by segregation variance gives a target of 1.964. The mean family fit was 1.945 and the marginal population slope was 3.870.")
        self.para("Strong enrollment retained 59.3% of children and shifted mean A by 8.21 percentage points. The mean family fit fell 0.348 below its target. With both matching terms and no inherited effect, the test rejected zero in 3.6% of draws.")
        self.note("Independent check of the ancestry-only discrepancy", "The first ancestry-only mean was 0.067 below target. In 1,500 new runs per cell, ancestry alone gave 2.003 vs 1.999 and both gave 1.966 vs 1.965. MCSE was 0.011 for each. See docs/simulation.md for seed 230019 and the target calculation.")
        self.end()

    def cloud(self):
        self.start("All of Us   /   1 of 3", "Rehearse the v9 workflow offline",
                   "Use the GRDR release fixture to test data intake, relationship inference and the sparse fit before accessing a controlled workspace. Everything on this page uses synthetic data.")
        self.h("Install the command-line dependencies")
        self.para("Complete the SNIPar installation on page 2 and stay in examples/wfadmix. Put bcftools, PLINK 2 and native KING on PATH. The tested versions were bcftools 1.22, PLINK 2.0.0-b.1.4 and KING 2.3.2. The driver reuses v9_height.py and king_batches.py from the sibling rdr_aou example.")
        self.code(r"""F=runs/grdr
python scripts/workbench_v9_fixture.py --out "$F"
awk 'BEGIN {print "ID1 ID2 PropIBD"} NR>1 {print $1,$2,$4}' \
  "$F/relationships_truth.tsv" > "$F/relatives.seg"
OMOP_ROWS="$F/clinical.tsv" N_PCS=2 TRAIN_PEOPLE=60 K_GRID="1 2" \
  KING_BATCH_SIZE=32 BATCH_PEOPLE=28 GRM="$F/relatives.seg" \
  bash scripts/workbench_pipeline.sh v9 "$F/release" "$F/maps.zip" runs/mock-v9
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
        self.para("Use the two- and three-source simulations for effect recovery. Keep all real identifiers, VCFs, models, individual estimates, logs and intermediate files inside the authorized workspace.", size=9.6, lead=13.5)
        self.end()

    def pilot(self):
        self.start("All of Us   /   2 of 3", "Run a Controlled Tier pilot",
                   "These steps target adult height in the All of Us v9 Controlled Tier. They are a protocol for an authorized workspace. No live cohort query or participant analysis was run for this release.")
        self.h("1   Confirm access, versions and private storage")
        self.para("Within an approved VM, install SNIPar and the tools on pages 2 and 11. Mount gs://vwb-aou-datasets-controlled/v9/ read-only. Use the "+ref("dictionary","v9 data dictionary")+" to check the Controlled Tier dataset wb-silky-artichoke-2408.C2025Q4R6. Stage the "+ref("map","GRCh38 PLINK map archive")+" and record its checksum. Replace the paths and billing project below.")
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
  bash scripts/workbench_pipeline.sh v9 "$RELEASE" "$MAP_ZIP" "$out" """)
        self.para("The adapter excludes flagged genomes and "+ref("issue","v9 issue 8 samples")+". It takes endpoints with PC-Relate kinship ≥ 0.15, checks VCF availability and samples intact groups connected at 0.10 before inspecting outcomes. The cap includes unphenotyped relatives. Discovery people are additional. The initial scans still read genome-wide release resources.")
        self.h("3   Verify the height definition")
        self.para("Inspect v9/audit.json and the SQL job in the workspace. The query takes the first qualifying program height from age 18 through 1 January 2025, using measurement 3036277, source 903133, unit 8582 and 100–250 cm. Outcomes require age, recorded sex and ten available PCs by default. The regression adjusts for measurement age and a male indicator. Parents can contribute genotypes without measured height.")
        self.end()

    def full(self):
        self.start("All of Us   /   3 of 3", "Audit the pilot before scaling",
                   "Keep the run directory private. Check which families contribute, what the ancestry labels mean and how much inherited variation remains. A completed job alone cannot answer those questions.")
        self.h("4   Verify relationships and marker support")
        self.para("The driver intersects phased WGS with the GRCh38 array scaffold, thinning to at least 50 kb spacing. Inspect FILTER and genotype quality. The v9 default accepts PASS and dot. Set ALLOW_DOT=0 for PASS only. Check long-range LD, per-chromosome gaps and imputed genotype concordance.")
        self.para("PLINK keeps markers with MAF ≥ 0.05 and missingness ≤ 0.01 for KING. Check king/relationships.kin_qc.json and roster/pedigree.json. Require kinship in [0.177, 0.354) and consistent parent–child or full-sibling evidence. Use a 15–60 year age gap for parent direction. Biological role stays unknown. Review excluded complex families.")
        self.h("5   Inspect each handoff")
        self.table(["Private record", "Checks before interpreting the next stage"],[
            ["grid/span.json", "All autosomes, adequate SNP density and map span"],
            ["model/diagnostics.json", "K, restarts, source profiles and held-out fit"],
            ["batches/*/qc/", "≥90% of count, bp and cM span per chromosome"],
            ["batches/*/phase/", "Dosage, unresolved origin and anchor disagreements"],
            ["diagnostics.json", "Same model and settings, masks and exclusions"],
            ["estimates.json", "Pooled and design-specific status, rank and uncertainty"]], [166,343], row=22, size=9.0)
        self.para("A child incompatibility rate above 0.5% stops the run. Investigate IDs and alleles first. Mask a parent before pedigree phasing and check predictions after revealing it. Compare accuracy and coverage across components, chromosomes and confidence cutoffs.")
        self.h("6   Expand in a fresh directory after validation")
        self.code(r"""unset PILOT_MAX_PEOPLE PILOT_SEED
GRM=/workspace/private/relatedness/relatives.seg SPARSE_THRESH=.05 \
  TRAIN_PEOPLE=192 K_GRID="1 2 3 4" BATCH_PEOPLE=64 DECODE_PEOPLE=16 \
  bash scripts/workbench_pipeline.sh v9 "$RELEASE" "$MAP_ZIP" \
    /workspace/private/height-admix-v9""")
        self.para("Use an independently checked relationship table as on page 9. The release kinship screen is incomplete for this purpose. Supplying GRM allows weaker edges across nuclear families. Compare grm.json and estimates.json within the same run. Omit GRM for stricter screening. Assess file descriptor limits, peak memory and temporary disk usage before increasing scale.")
        self.end()

    def report(self):
        self.start("Reference   /   Interpretation and checks", "Decide what can be reported",
                   "The result is an association with inherited variation within the informative families. It cannot establish an intrinsic difference between populations or assign a social identity.")
        self.h("Use a different statistically phased VCF")
        self.para("Place a phased raw.vcf, independent train.vcf and a headerless unrelated.txt in one input directory. Add the tab-separated files below. Use an empty outcome field for unmeasured parents. In pairs.tsv provide measured IBD0 or leave it blank and add a verified KING type.")
        self.table(["File", "Required columns in order"], [
            ["samples.tsv", "id   birth_year   role   pass_qc   y   [age   male]"],
            ["pairs.tsv", "i.s   j.s   kin   ibd0   [king]"],
            ["markers.tsv", "chrom   pos   ref   alt"],
            ["map.tsv", "chrom   pos   cm"]], [151,358],row=21)
        self.code("""bash scripts/workbench_pipeline.sh run "$INPUT" "$NEW_OUT" """)
        self.h("Stop or repeat when a check fails")
        self.para("<b>Source split or rank failure.</b> Examine near-constant transmissions, the omitted component and residual variation. Align models on common allele frequencies. Report an unidentified axis as unavailable. Avoid treating the "+ref("lai","ancestry-selected v9 LAI release")+" as the sampling frame when studying single-source families.")
        self.para("<b>Unexpected phase or ancestry disagreement.</b> Reconcile IDs, build, REF/ALT, map and copy order. Keep the corrected VCF and its orientation evidence together. Reproject if a file or its checksum changes. Vary the marker grid, confidence and posterior cutoffs on matched families.")
        self.para("<b>Design disagreement.</b> Examine recruitment, sibling effects, silent sample loss and family relatedness. State the baseline, units, supported source count, covariates, uncertainty method and sensitivity to alternative settings. Distinguish model-based uncertainty from variation across phasing and ancestry fits.")
        self.note("Disclosure review for All of Us", "Keep all participant-derived files inside the workspace. Review any proposed summaries under the "+ref("policy","Data and Statistics Dissemination Policy")+". Suppress direct and derivable counts from 1 through 20, including counts recoverable by subtraction.", True)
        self.h("Methods and reproducibility")
        self.para(ref("guan","Guan et al. on observed transmissions")+"   •   "+ref("wang","Wang et al. on family ancestry estimates")+"   •   "+ref("veller","Veller et al. on weighting")+". The examples/wfadmix directory contains the code, extended methods in docs/ and aggregate checks in results/. Rebuild both documents with scripts/build_guide.py.", size=9.35, lead=13.6)
        self.end()


class WorkflowSVG:
    """Reuse the release diagram as an accessible vector image in the HTML manual."""
    def __init__(self, path):
        self.y = 0
        self.items = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{M-4} -4 {L+8:.2f} 332"'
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
            for write in (g.quick, g.beagle, g.phase, g.learn, g.three, g.audit, g.models, g.grm,
                          g.assort, g.cloud, g.pilot, g.full, g.report):
                write()
        g.c.save()


if __name__=="__main__":
    main()
