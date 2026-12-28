"""Recalculate key statements from the published summaries with the standard library.

This fast consistency check does not access the network or remeasure a telescope image.
Run reproduce.py separately for the underlying analysis.
"""
from collections import Counter
import csv
from pathlib import Path
from statistics import mean,median
import unittest

HERE=Path(__file__).resolve().parent
RESULTS=HERE/"results"


def rows(name,**where):
    with (RESULTS/f"{name}.csv").open(encoding="utf-8",newline="") as f:
        return [r for r in csv.DictReader(f) if all(r[k]==str(v) for k,v in where.items())]


def ratio(later,earlier):
    return 10**(-.4*(float(later)-float(earlier)))


def one(name,**where):
    r,=rows(name,**where)
    return r


class PublishedResults(unittest.TestCase):
    def test_pixel_losses(self):
        a=rows("events")
        self.assertEqual({r["event"] for r in a},set("ABCDEF"))
        for r in a:
            for coord in "xy":
                self.assertEqual(round(float(r[coord])),int(r["peak_"+coord]))
            self.assertTrue(all(float(r[c+"_pct"])>0 for c in ("core","aperture","weighted","annulus")))
        for sample in rows("pair",flux="core"):
            self.assertAlmostEqual((float(sample["t2"])-float(sample["t1"]))*24,
                                   float(sample["separation_h"]),places=4)

    def test_resolved_pair(self):
        a=sorted(rows("paired_transits",keep=True),key=lambda r:float(r["bjd_tdb"]))
        self.assertEqual(len(a),32)
        groups=[]
        for r in a:
            if not groups or float(r["bjd_tdb"])-float(groups[-1][-1]["bjd_tdb"])>1:
                groups.append([])
            groups[-1].append(r)
        self.assertEqual(len(groups),22)
        values=[[median(float(r[k]) for r in g) for g in groups] for k in ("delta_sw","delta_ne")]
        mad=[median(abs(v-median(x)) for v in x) for x in values]
        self.assertAlmostEqual(mad[0]/mad[1],10.812,places=3)
        for i in range(0,len(groups),2):
            sw,ne=(abs(x[i+1]-x[i]) for x in values)
            self.assertGreater(sw,ne)

    def test_catalog_against_apertures(self):
        ranked=rows("ranking")
        self.assertEqual(len(ranked),529)
        self.assertEqual({r["Mon"] for r in ranked[:5]},{"94","423","935","349","491"})
        s={r["seq"]:float(r["dm_r"]) for r in ranked[:5]}
        checks=rows("image_check")
        self.assertEqual(len(checks),40)
        self.assertTrue(all(float(r["delta"])*s[r["seq"]]>0 for r in checks))

    def test_held_out_forecast(self):
        data=rows("withheld",radius="2.5000000")
        self.assertEqual(len(data),16)
        keyed={(r["night"],r["fid"]):r for r in rows("forecast")}
        self.assertEqual(len(keyed),len(data))
        for r in data:
            frozen=keyed[r["night"],r["band"]]
            self.assertAlmostEqual(float(frozen["pred"]),float(r["pred"]),places=5)
        for band,n in [("1",7),("2",9)]:
            subset=[r for r in data if r["band"]==band]
            self.assertEqual(len(subset),n)
            def error(key):
                return mean(abs(float(r["mag"])-float(r[key])) for r in subset)
            self.assertLess(error("pred"),min(.50,error("constant"),error("last_season")))
            self.assertLess(float(one("other_baselines",band=band,model="bright_quartile")["mae"]),error("pred"))
        old=one("seasons",seq=5988,year=2024,band=2)["med"]
        new=median(float(r["mag"]) for r in data if r["band"]=="2" and r["night"]>="2026-08")
        self.assertAlmostEqual(ratio(new,old),3.2,places=1)

    def test_infrared(self):
        a=rows("matched_strict")
        complete=[s for s,n in Counter(r["seq"] for r in a).items() if n==12]
        self.assertEqual(len(complete),149)
        self.assertEqual([r["seq"] for r in sorted(rows("family_strict"),key=lambda r:float(r["rho"]))[:2]],
                         ["3807","5360"])
        m=[one("matched_strict",seq=5360,date=f"{y}-10-04") for y in (2019,2021)]
        self.assertAlmostEqual(ratio(m[1]["r"],m[0]["r"]),.41,places=2)
        self.assertAlmostEqual(ratio(m[1]["w2"],m[0]["w2"]),1.62,places=2)
        visits=rows("alert_history")
        self.assertEqual(len(visits),19)
        for band in ("w1","w2"):
            self.assertEqual(min(visits,key=lambda r:float(r[band]))["date"],"2019-03-08")

    def test_gq_mon(self):
        m={r["night"]:r["mag"] for r in rows("late_images",seq=5106,band=1,north=False,radius="2.5000000")}
        self.assertAlmostEqual(ratio(m["2026-01-19"],m["2025-12-22"]),.107,places=3)
        self.assertAlmostEqual(ratio(m["2026-10-19"],m["2026-09-23"]),7.65,places=2)
        for start,count,sign in [("2025-12",4,-1),("2026-09",3,1)]:
            cameras=rows("ground_cameras",seq=5106,limit="0.1400000",early=start)
            self.assertEqual(len(cameras),count)
            self.assertTrue(all(float(r["delta"])*sign>0 for r in cameras))

    def test_blinker_amplitudes(self):
        for star,hi,lo in [(21,2019,2023),(56,2022,2020)]:
            a,b=[one("rhythms",Mon=star,year=y) for y in (hi,lo)]
            for days in (3,7,14,28):
                key=f"radius_{days}"
                self.assertGreater(float(a["amp"])-float(a[key]),float(b["amp"])+float(b[key]))
            for r in rows("recovery",Mon=star):
                if r["tested_period"]==r["injected_period"]:
                    self.assertGreater(float(r["q025"]),float(b["amp"]))

    def test_double_dip(self):
        d=rows("double_search")
        trials={(r["width_h"],r["aperture"],r["search"]) for r in d}
        self.assertEqual(len(trials),24)
        for w,a,s in trials:
            sample=rows("double_search",width_h=w,aperture=a,search=s)
            self.assertEqual(max(sample,key=lambda r:float(r["weakest_rise_pct"]))["sector"],"111")
        null=one("double_surrogates",sector="all")
        self.assertEqual(sum(int(r["count"]) for r in rows("double_histogram")),int(null["draws"]))
        self.assertAlmostEqual(int(null["at_least"])/int(null["draws"]),.4484,places=4)

    def test_neighbors(self):
        s=rows("nearby_summary")
        self.assertEqual(len(s),8)
        self.assertTrue(all(abs(float(r["rho"]))<.09 for r in s))
        self.assertTrue(all(float(r["bright_gain_5988"])>1.6 and float(r["bright_gain_6029"])<0 for r in s))

    def test_frozen_phase_groups(self):
        schedule=rows("phase_frames")
        self.assertEqual(len({r["date"] for r in schedule}),36)
        for rad in ("2.5000000","3.5000000"):
            data={r["date"]:r for r in rows("phase_photometry",radius=rad)}
            self.assertEqual(len(data),36)
            delta={}
            for year in ("2019","2023","2025"):
                groups={"high":[],"low":[]}
                for r in schedule:
                    if r["year"]==year:
                        x=data[r["date"]]
                        self.assertEqual(x["group"],r["group"])
                        groups[r["group"]].append(float(x["flux"]))
                hi,lo=groups["high"],groups["low"]
                self.assertEqual((len(hi),len(lo)),(6,6))
                delta[year]=median(hi)-median(lo)
                if year=="2025":
                    self.assertGreater(min(hi),max(lo))
                score=one("phase_scores",radius=rad,year=year)
                self.assertAlmostEqual(delta[year],float(score["diff"]),places=5)
                self.assertEqual(sum(x>y for x in hi for y in lo),int(score["winning"]))
            smaller=min(delta["2019"],delta["2025"])
            self.assertGreater(smaller,.18)
            self.assertLess(abs(delta["2023"]),.5*smaller)

    def test_flagged_windows_are_separate(self):
        clean=rows("other_dips",Mon=6975)
        self.assertEqual(len(clean),5)
        t0=min(float(r["btjd"]) for r in clean)
        extra=rows("early_check",max_sky="250.0000000")
        self.assertEqual(len(extra),2)
        for r,k in zip(extra,[2,1]):
            self.assertAlmostEqual(float(r["btjd"]),t0-2.8*k,places=4)
            self.assertEqual(int(r["peak_x"]),round(float(r["x"])))
            self.assertEqual(int(r["peak_y"]),round(float(r["y"])))
        shifts=[r for r in rows("early_shifts") if r["pct1"] and r["pct2"]]
        self.assertEqual(len(shifts),105)
        bound=min(float(r["core_pct"]) for r in extra)
        self.assertEqual(sum(min(float(r["pct1"]),float(r["pct2"]))>=bound for r in shifts),7)


if __name__=="__main__":
    unittest.main(verbosity=2)
