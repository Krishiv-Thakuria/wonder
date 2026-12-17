"""Generate the three-page CM Dra review note from the published point tables."""

from cmreview import np, read, local
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor as color
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase.pdfmetrics import stringWidth
import sys

url = "https://github.com/Krishiv-Thakuria/wonder/blob/main/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/"
ink = "#132D46"
teal = "#006D68"
muted = "#476178"
red = "#AE4426"
sky = "#EAF4F4"
line = "#CFDBE0"
regular = "Helvetica"
bold = "Helvetica-Bold"
c = canvas.Canvas("CM-Draconis-review.pdf", pagesize=(612, 792), pageCompression=1)
c.setTitle("CM Draconis | A 27.93-day signal for independent review")
c.setAuthor("Krishiv Thakuria")


def txt(x, y, t, size=10, f=regular, col=ink, align="left"):
    w = stringWidth(t, f, size)
    if align == "mid":
        x -= w / 2
    if align == "right":
        x -= w
    assert 16 <= x and x + w <= 596, (x, t, w)
    c.setFillColor(color(col))
    c.setFont(f, size)
    c.drawString(x, y, t)


def rule(x, y, X, Y, col=line, size=0.7):
    c.setLineWidth(size)
    c.setStrokeColor(color(col))
    c.line(x, y, X, Y)


def box(x, y, w, h, col):
    c.setFillColor(color(col))
    c.rect(x, y, w, h, stroke=0, fill=1)


def para(y, t, n=4, x=42, width=528, size=10.6, lead=14.5, col=ink):
    lines = simpleSplit(t, regular, size, width)
    assert len(lines) <= n, (len(lines), t)
    for i, v in enumerate(lines):
        txt(x, y - i * lead, v, size, regular, col)


def link(x, y, t, h, size=9):
    w = stringWidth(t, bold, size)
    txt(x, y, t, size, bold, teal)
    rule(x, y - 2, x + w, y - 2, teal, 0.45)
    c.linkURL(
        h if h.startswith("http") else url + h,
        (x, y - 4, x + w, y + size + 2),
        relative=0,
        thickness=0,
    )


def top(i, lab, title):
    box(42, 748, 12, 12, teal)
    txt(62, 750, "CM DRACONIS    /    TIC 199574208", 9, bold, teal)
    txt(570, 750, lab.upper(), 9, bold, muted, "right")
    rule(42, 738, 570, 738)
    txt(42, 702, title, 23, bold)
    rule(42, 47, 570, 47)
    txt(
        42,
        30,
        "Krishiv Thakuria     /     UC Berkeley student     /     16 December 2026",
        9,
        regular,
        muted,
    )
    txt(570, 30, f"REVIEW NOTE     {i} / 3", 9, bold, muted, "right")


def section(y, t):
    txt(42, y, t, 13, bold)


def table(y, head, rows, cols, height=21):
    box(42, y - 6, 528, height, sky)
    for i, row in enumerate([head] + rows):
        v = y - i * height
        for j, word in enumerate(row):
            txt(
                cols[j],
                v,
                word,
                9.3,
                bold if i == 0 else regular,
                teal if i == 0 else ink,
                "left" if j == 0 else "right",
            )
        rule(42, v - 6, 570, v - 6)


def plot(s, bottom, height):
    for p in (1, 2):
        data = [
            r
            for r in read("cmreviewdata.csv")
            if int(r["sector"]) == s and int(r["part"]) == p
        ]

        def col(k):
            return np.array([float(r[k]) for r in data])

        t, y = col("time"), col("ppm")
        if s == 56:
            m = col("forward")
            x, z = local(t, y, m, p)
            xmin, xmax = -135, 135
            xticks = [-120, -60, 0, 60, 120]
            width = 10
            name = [
                "First crossing   /   BTJD 2849.2550",
                "Second crossing   /   BTJD 2849.6147",
            ][p - 1]
        else:
            m = col("Martin_shape")
            x = (t - 2011) * 24
            z = y - np.polyval(np.polyfit(x, y, 1), x)
            xmin, xmax = (-3, 8) if p == 1 else (12, 22.5)
            xticks = [-2, 0, 2, 4, 6] if p == 1 else [12, 14, 16, 18, 20, 22]
            width = 1 / 6
            name = [
                "Earlier interval   /   no listed flare",
                "Later interval   /   cataloged flare",
            ][p - 1]
        left = 71 + (p - 1) * 263
        w = 230

        def X(a):
            return left + (a - xmin) * w / (xmax - xmin)

        def Y(a):
            return bottom + (a + 5000) * height / 13000

        txt(left, bottom + height + 12, name, 9.4, bold)
        for v in [-4000, -2000, 0, 2000, 4000, 6000, 8000]:
            rule(left, Y(v), left + w, Y(v), line if v else muted, 0.4 if v else 0.8)
            if p == 1:
                txt(
                    left - 5,
                    Y(v) - 3,
                    str(v // 1000) if not v else str(v),
                    7.6,
                    regular,
                    muted,
                    "right",
                )
        for v in xticks:
            txt(X(v), bottom - 10, str(v), 8, regular, muted, "mid")
        assert min(z) > -5000 and max(z) < 8000
        if p == 2 and s == 26:
            fl = (2011.697766 - 2011) * 24
            rule(X(fl), bottom, X(fl), bottom + height, red, 1)
        for a, b in zip(x, z):
            c.setFillColor(color("#ABC1CE"))
            c.circle(X(a), Y(b), 1.05, fill=1, stroke=0)
        for j in range(len(x) - 1):
            if x[j + 1] - x[j] < width:
                rule(X(x[j]), Y(-m[j]), X(x[j + 1]), Y(-m[j + 1]), teal, 1.6)
        for a in np.arange(xmin, xmax, width):
            good = (x >= a) & (x < a + width)
            if sum(good) >= 3:
                c.setFillColor(color(ink))
                c.circle(
                    X(np.mean(x[good])), Y(np.median(z[good])), 2.1, fill=1, stroke=0
                )
    txt(
        315,
        bottom - 26,
        "Minutes from predicted center" if s == 56 else "Hours from BTJD 2011.0",
        9,
        bold,
        muted,
        "mid",
    )
    c.saveState()
    c.translate(27, bottom + height / 2)
    c.rotate(90)
    c.setFillColor(color(muted))
    c.setFont(bold, 8.3)
    c.drawCentredString(0, 0, "Relative flux (ppm)")
    c.restoreState()
    txt(44, bottom - 44, "Light dots   2-min TESS data", 8.5, regular, muted)
    txt(208, bottom - 44, "Dark dots   10-min medians", 8.5, bold)
    txt(406, bottom - 44, "Green line   predicted loss", 8.5, bold, teal)


top(1, "Candidate signal  /  Unconfirmed", "Testing a 27.93-day signal in CM Draconis")
para(
    675,
    "Could a body orbiting both stars explain the timing of these dips? I am seeking an independent extraction of two TESS visits. The dips match a forecast in Sector 56, but fits omitting Sector 26 fail there. Stellar activity, an unresolved blend and instrumental effects remain possible.",
    3,
)
section(614, "The strongest test   /   TESS Sector 56")
para(
    593,
    "I published the forward orbit and crossing windows before retrieving this visit. The model put two dips 8 h 38 min apart. Both windows showed dimming. The pair ranked first among 17 usable dates at matching binary phases. Both observed depths fell short of the prediction.",
    3,
)
plot(56, 387, 134)
table(
    308,
    ["Predicted peak (BTJD)", "Samples", "Predicted (ppm)", "Measured (ppm)"],
    [["2849.2550", "21", "1,554", "1,275"], ["2849.6147", "26", "1,591", "1,010"]],
    [49, 279, 420, 562],
)
para(
    238,
    "These are means where the exposure-averaged prediction exceeds 800 parts per million (ppm). A separate local line was fitted outside each event to the aperture flux. BTJD is BJD on the TDB time scale minus 2,457,000 days. The stars are unresolved.",
    3,
    size=9.6,
    lead=13,
    col=muted,
)
section(182, "What the model assumes")
para(
    161,
    "The model assumes crossings of both stars in a 1.26839-day binary. A forward gravitational fit to 26 selected short events gives a mean interval of 27.93339 days and a radius of 1.55 Earth radii. The radius depends on the trajectory, stellar radii and dilution. The fit excluded the problematic long event on page 2.",
    3,
)
link(
    42,
    82,
    "Frozen orbit and dates",
    "https://github.com/Krishiv-Thakuria/wonder/blob/04f898b725f1dad7ae17e217b8854ad124d0023e/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMORBIT.md",
)
link(216, 82, "Sector 56 comparison", "CMRESERVE.md")
link(389, 82, "TESS archive", "https://archive.stsci.edu/tess/")
c.showPage()
top(2, "Contrary evidence", "The missed crossings in Sector 26")
para(
    675,
    "Six trajectories fitted without Sector 26 predicted a long early dip and a shorter late one. All six fit the aperture measurements worse than a local baseline in both intervals. This is the strongest objection to a single planet following the proposed orbit.",
    3,
)
plot(26, 460, 136)
para(
    395,
    "The green curve shows one omitted-visit prediction (Martin stellar parameters, free orbit shape). Each panel subtracts a straight line from the data for display. The red line marks the flare peak. Scores below separately refit the baseline with and without each template, allowing for correlated noise.",
    3,
    size=9.5,
    lead=13,
    col=muted,
)
section(339, "Does a flare explain the miss?")
para(
    318,
    "Seli et al. cataloged a flare at BTJD 2011.697766, inside the later predicted crossing. Their catalog uses the same TESS light. It lists no flare during the earlier crossing, though a weaker event could have escaped detection. Fitting a typical pulse from 20 other short flares favors a transit in only two of six late fits.",
    3,
)
table(
    249,
    ["Interval and exclusion", "Gain across six models", "Deep samples left"],
    [
        ["Early, no cut", "-20.77 to -15.49", "145 to 156"],
        ["Late, no cut", "-16.20 to -10.91", "36 to 41"],
        ["Late, within 10 min of peak", "-5.95 to -1.72", "26 to 31"],
        ["Late, within 20 min of peak", "-3.62 to -0.23", "18 to 21"],
        ["Late, within 40 min of peak", "+2.46 to +3.68", "6 to 8"],
    ],
    [49, 394, 562],
    19,
)
para(
    125,
    "Gain is the decrease in covariance-weighted squared residuals from adding the fixed transit. Positive values favor a transit. Only the widest cut turns all six later gains positive. That cut removes most samples with predicted loss above 800 ppm. This retrospective test leaves the early miss unresolved.",
    3,
    size=9.6,
    lead=13,
)
link(42, 68, "Seli et al. flare catalog", "https://zenodo.org/records/14179313")
link(212, 68, "Orbit omissions", "CMELLIPTIC.md")
link(380, 68, "Flexible flare fits", "CMFLARETRIAL.md")
c.showPage()
top(3, "Methods and review request", "How to challenge the signal")
section(669, "1   Check whether the timing repeats")
para(
    648,
    "The initial search used 14 TESS sectors. I recorded 72 paths and tested three periods per path on nine later sectors. Seven had usable coverage. All 13 covered windows for the leading path dimmed in both flux products, which share exposures. A separate median check including Sector 56 found 14 of 15 windows dimmer. I obtained the same count using detector counts, including after excluding the brightest eclipse pixel.",
    4,
)
para(
    577,
    "The original winner used a reverse-motion template at 27.933203 days. I later corrected a direction label error in the coarse search. The direct test reproduces all 216 scores. The forward orbit on page 1 is a subsequent fit. The data do not establish the direction of motion.",
    3,
)
section(515, "2   Compare against shifted dates")
para(
    494,
    "For each schedule I kept the best score across 216 frozen trials, including brightenings. The observed score was 14.31087. The first row samples random shifts. The others count every combination on a 16,384-bin phase grid, including the original schedule. These controls apply only to this trial bank.",
    3,
)
table(
    430,
    ["Phase shifts across nine sectors", "Schedules", "Matches or higher", "Maximum"],
    [
        ["Independent in each sector", "131,072", "0", "11.00"],
        ["Three groups of three", "4,398,046,511,104", "689,727", "17.91"],
        ["Two groups of five and four", "268,435,456", "1,607", "16.68"],
        ["One common shift", "16,384", "61", "16.68"],
    ],
    [49, 348, 469, 562],
    19,
)
para(
    329,
    "All two-group matches reuse at least 63% of their samples from the original windows. In the three-group test, brightenings win 468,084 of the matching schedules. Stellar activity, instrumental effects and selection across targets prevent interpreting these counts as the probability of a planet.",
    3,
    size=9.7,
    lead=13,
)
section(273, "3   Reproduce the strongest and weakest observations")
para(
    252,
    "The review kit includes the aperture measurements and fixed predictions. Run the commands below to verify all 829 samples against the TESS FITS files. Then run python cmrevieworbit.py to recalculate the Sector 56 forecast from the published orbital state.",
    3,
)
box(42, 165, 528, 40, sky)
txt(53, 189, "python -m pip install numpy scipy astropy", 9.6, "Courier")
txt(53, 175, "python cmreview.py --archive", 9.6, "Courier")
para(
    141,
    "Please extract Sectors 56 and 26 from the pixels with your own aperture and activity model. Can one path explain both visits without moving the dips individually? Independent confirmation and priority remain open.",
    3,
    size=10,
    lead=13,
)
link(42, 72, "Review kit and data", "CMREVIEW.md")
link(172, 72, "Direction correction", "CMORIENTATION.md")
link(313, 72, "Catalog checks", "CMCATALOG.md")
link(432, 72, "Original comparison", "CMTEST.md")
c.showPage()
c.save()
