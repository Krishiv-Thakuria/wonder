"""Build a small local gallery, or one self-contained file with --embed."""
import argparse
from base64 import b64encode
from html import escape
from pathlib import Path

BASE="https://github.com/Krishiv-Thakuria/wonder/blob/main/make-multiple-small-original-discoveries-about-nasa-s-christ/"
CARDS=[
("Mon-21","A three-day rhythm","A rhythm fades, then strengthens",
 "From November 2025 to March 2026, all six nights predicted to be bright outshone all six predicted to be faint. The difference was nearly five times the one measured in the 2023 season.",
 "A close companion shares the same patch of light. The change could involve the shape or timing of the wave.",
 [("Thirty-six nights","phase_groups","PHASE_RESULT.md"),("TESS images","mon21","README.md#two-returning-blinkers"),("Chance pairs","doublet","DOUBLETS.md")]),
("Mon-56","A quiet season","A six-day wave came back into view",
 "The wave was hard to see in 134 visits in the 2020 season. Two years later, it accounted for more than half the variation in green light.",
 "A regular wave can weaken if its timing drifts. These observations cannot tell us whether the star’s spin changed.",
 [("Eight seasons","rhythms","RHYTHMS.md"),("TESS images","mon56","README.md#two-returning-blinkers")]),
("V366 Mon","The bright return","A bright return after three faint seasons",
 "It was faint in 2018, 2021 and 2024. A prediction fixed before measuring later images correctly anticipated brighter light in 2026.",
 "A simple prediction that the star would always be bright did slightly better. The dates of future dips remain uncertain.",
 [("The prediction","wave","RECURRENCE.md"),("Its neighbor","neighbors","RECURRENCE.md#could-a-nearby-variable-be-fooling-us")]),
("GQ Mon","A four-week fade","Nine tenths of the light went missing",
 "From late December 2025 to mid-January 2026, the star faded to about a tenth of its earlier green brightness. In a separate autumn swing it brightened nearly eightfold.",
 "This star was already known to vary. Older measurements include swings this large, so the dates matter here.",
 [("Two telescopes","two_swings","FOLLOWUP.md"),("Seasonal context","seasons","OPTICAL.md")]),
("Mon-349","Staying faint","A star that stayed faint for years",
 "This star grew fainter across several seasons. Sixteen later pictures still put it near the level it reached in 2023 and 2024. Find it in the bottom row.",
 "A brighter neighbor adds light to measurements made with coarser cameras.",
 [("Recent pictures","two_swings","FOLLOWUP.md"),("Earlier changes","exposures","IMAGES.md")]),
("Mon-94","A bright neighbor","A small star brightens beside a glaring one",
 "In the top row, extra light appears inside the circle. The change persists even if only the northern half of the star’s image is measured.",
 "Light from the bright neighbor makes the size of the change uncertain. A second network yielded no usable comparison.",
 [("Difference images","exposures","IMAGES.md"),("Seven seasons","seasons","OPTICAL.md")]),
("Mon-935","Opposite directions","Fainter to the eye, brighter in infrared",
 "Between October 2019 and October 2021, the star’s red light fell to 41% of its earlier level. Infrared light at the same position rose to 162%.",
 "The observations span years. Individual nights do not track as closely. This star may lie behind the cluster.",
 [("NASA infrared images","infrared","INFRARED.md"),("The wider search","population","FIELD.md")]),
("Gaia19ave","An infrared high","An infrared high followed a visible fade",
 "An alert drew attention to this star’s fading in February 2019. A March visit found it at its brightest in two infrared colors among 19 visits.",
 "The alert was already public. The timing comparison is the lead. Its distance and the cause of the change are uncertain.",
 [("The alert","alert","FIELD.md"),("The wider search","population","FIELD.md")]),
("Mon-6975","Two close stars","Which star changed more?",
 "The southwestern star’s visible brightness varied about eleven times as much as its neighbor’s in paired visits. This backs an earlier idea from their spectra.",
 "The newer telescope images blend the pair. Two possible earlier dips come from a week flagged for stray light.",
 [("The pair","mon6975","PAIR.md"),("Two candidates","early","EARLY.md")]),
("Mon-1165","A lasting signal","Four windows, a familiar beat",
 "The strongest rhythm near this star took about five and a half days in each of four observing windows across eight years.",
 "A similarly bright neighbor is about one telescope pixel away. We cannot say which star carried the whole signal.",
 [("Four windows","mon1165","PAIR.md#another-long-lived-rhythm")]),
]

PAGE="""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="light">
<title>Christmas Tree Cluster • Ten stories in starlight</title>
<style>
*{box-sizing:border-box}
body{margin:0;background:#f4f5ef;color:#142e43;font:16px/1.5 system-ui,sans-serif}
header{background:#113248;color:white}
header>div,main,footer{width:min(1320px,94vw);margin:auto}
header>div{display:flex;justify-content:space-between;align-items:center;padding:19px 0;gap:12px}
header b{font-size:clamp(18px,2vw,25px);letter-spacing:-.6px}
header span{color:#a6d8cf;font-size:.76rem;font-weight:600;letter-spacing:1.5px}
main{display:grid;grid-template-columns:233px minmax(0,1fr);gap:clamp(20px,4vw,58px);padding:28px 0}
nav{display:grid;gap:4px;align-content:start}
button{font:inherit;cursor:pointer;color:inherit}
nav button{border:1px solid transparent;text-align:left;background:transparent;display:flex;align-items:center;padding:10px;border-radius:7px;gap:14px}
nav b{display:block;font-size:.96rem}nav small{display:block;color:#536578;font-size:.8rem}
nav em{font-style:normal;font-size:12px;font-weight:bold;color:#35746f;font-variant-numeric:tabular-nums}
nav button:hover{background:#e6ece7}
nav button[aria-pressed=true]{background:white;border-color:#a7c6be;box-shadow:inset 4px 0 #08786b}
button:focus-visible,a:focus-visible{outline:3px solid #ce5925;outline-offset:2px}
.label{text-transform:uppercase;letter-spacing:1.7px;font-size:12px;font-weight:bold;color:#096d67}
h1{font-family:Georgia,serif;font-weight:500;font-size:clamp(30px,3.5vw,46px);letter-spacing:-1.1px;line-height:1.1;margin:7px 0 13px}
p{margin:.6rem 0;max-width:76ch}article>p{font-size:1.06rem}
aside{color:#465568;margin:8px 0 19px;font-size:.93rem;max-width:88ch}
aside b{color:#924525;margin-right:.5em}
.tools{display:flex;align-items:center;flex-wrap:wrap;gap:7px;padding:5px 0 12px}
.tools button,.tools a{background:transparent;border:1px solid #a7bab9;font-weight:600;border-radius:6px;padding:6px 11px;font-size:.85rem}
.tools button[aria-pressed=true]{background:#066761;border-color:#066761;color:white}
.tools a{margin-left:auto;text-decoration:none;color:#116b67}
figure{margin:0;background:white;border:1px solid #dce4e4;border-radius:9px;overflow:hidden}
img{display:block;width:100%;height:auto;margin:auto}
.zoom{display:block;padding:0;width:100%;border:0;cursor:zoom-in;background:white}
.zoom span{color:#096d67;font-size:13px;font-weight:600;display:block;text-align:right;padding:0 20px 14px}
.zoom:focus-visible{outline-offset:-4px}
dialog{padding:0;max-width:96vw;width:1280px;border:0;border-radius:12px;color:#142e43;background:white;max-height:95vh}
dialog::backdrop{background:rgba(8,26,37,.78)}
dialog>div{display:flex;justify-content:space-between;align-items:center;gap:5px;padding:10px 15px}
dialog button{border:0;background:#07675f;color:white;border-radius:6px;padding:7px 12px}
dialog section{overflow:auto;max-height:calc(95vh - 70px)}
dialog img{min-width:1024px}
footer{font-size:.87rem;color:#516372;padding:18px 0 30px;border-top:1px solid #d2dcda}
a{color:#006661;text-underline-offset:3px}
[hidden]{display:none!important}
@media(max-width:760px){header>div{display:block}header span{display:block}main{display:block;padding-top:10px}nav{display:flex;overflow-x:auto;padding:4px 0 12px;margin-bottom:14px}nav button{flex-shrink:0}nav em{display:none}.tools a{margin-left:0}article>p{font-size:1rem}h1{letter-spacing:-.6px}}
@media print{header,nav,.tools,footer{display:none}main{display:block}article[hidden]{display:block!important;break-before:page}figure:not(:first-of-type){display:none}img{max-height:63vh;object-fit:contain}}
</style></head>
<body><header><div><b>Christmas Tree Cluster</b><span>NGC 2264 &nbsp; / &nbsp; DECEMBER 2026</span></div></header>
<main><nav aria-label="Choose a star">_NAV_</nav>
<section aria-live="polite">_CARDS_</section></main>
<footer>Ten systems in the direction of NGC 2264. These are candidate observations of known variables. Membership and priority remain open.
<a href="_BASE_README.md" target="_blank" rel="noopener">Read the research guide ↗</a>
<br>Images and measurements from NASA TESS and NEOWISE, ZTF, ESA Gaia and ASAS-SN. Each report links to its data sources and code.</footer>
<dialog aria-label="Enlarged figure"><div><b></b><button>Close</button></div><section><img alt=""></section></dialog>
<script>
const lightbox=document.querySelector("dialog");
lightbox.querySelector("button").onclick=()=>lightbox.close();
document.querySelectorAll(".zoom").forEach(b=>b.addEventListener("click",()=>{
  const pic=b.querySelector("img"), target=lightbox.querySelector("img");
  target.src=pic.src;
  target.alt=pic.alt;
  lightbox.querySelector("b").textContent=pic.alt;
  lightbox.showModal();
  lightbox.querySelector("section").scrollTo(0,0);
}));
const stars=[...document.querySelectorAll("nav button")];
const cards=[...document.querySelectorAll("article")];
function choose(i){
  stars.forEach((s,j)=>s.setAttribute("aria-pressed",String(i===j)));
  cards.forEach((a,j)=>a.hidden=(i!==j));
}
stars.forEach((s,i)=>s.addEventListener("click",()=>choose(i)));
cards.forEach(a=>{
  const buttons=[...a.querySelectorAll(".tools button")], figs=[...a.querySelectorAll("figure")];
  buttons.forEach((b,i)=>b.addEventListener("click",()=>{
    buttons.forEach((v,j)=>v.setAttribute("aria-pressed",String(i===j)));
    figs.forEach((v,j)=>v.hidden=(j!==i));
    a.querySelector("a").href=b.dataset.report;
  }));
});
</script></body></html>"""


def build(embed=False):
    nav=[]
    items=[]
    for i,(name,sub,title,body,limit,panels) in enumerate(CARDS):
        active=str(i==0).lower()
        hide="" if i==0 else " hidden"
        nav.append(f'<button aria-pressed="{active}"><em>{i+1:02d}</em><span><b>{name}</b><small>{sub}</small></span></button>')
        buttons=[]
        figures=[]
        for j,(label,image,report) in enumerate(panels):
            path=Path("results")/(image+".png")
            assert path.exists() and Path(report.split("#")[0]).exists()
            src=str(path.as_posix())
            if embed:
                src="data:image/png;base64,"+b64encode(path.read_bytes()).decode()
            link=BASE+report
            buttons.append(f'<button aria-pressed="{str(j==0).lower()}" data-report="{link}">{label}</button>')
            hidepic="" if j==0 else " hidden"
            figures.append(f'<figure{hidepic}><button class="zoom"><img alt="{escape(name+" • "+label)}" src="{src}"><span>Enlarge image ＋</span></button></figure>')
        items.append(f'<article{hide}><div class="label">{i+1:02d} / {len(CARDS)} &nbsp; {name}</div>'
                     f'<h1>{escape(title)}</h1><p>{escape(body)}</p><aside><b>What remains open</b>{escape(limit)}</aside>'
                     f'<div class="tools">{"".join(buttons)}<a href="{BASE+panels[0][2]}" target="_blank" rel="noopener">Evidence and code ↗</a></div>'
                     f'{"".join(figures)}</article>')
    return PAGE.replace("_BASE_",BASE).replace("_NAV_","".join(nav)).replace("_CARDS_","".join(items))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--embed",type=Path,metavar="OUTPUT",help="Write a standalone version with charts embedded")
    a=parser.parse_args()
    dest=a.embed or Path("gallery.html")
    dest.write_text(build(a.embed is not None),encoding="utf-8")
