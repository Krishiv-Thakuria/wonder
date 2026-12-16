"""Vary wave amplitude by quarter using only phases outside the forecast events."""

from turn414 import np, source, write, waves, fields, light, portion, summary


def main():
    out = []
    parts = []
    for host in ["414", "136"]:
        rows = source(f"turn{host}check.csv")
        k = rows[0]["kic"]
        for mode in ["train", "check"]:
            a = light(k, fields(mode)[k])
            for r in rows:
                group = portion(a, r["mode"])
                period, epoch, width, rate = map(
                    float, [r[x] for x in ["p", "e", "width", "frequency"]]
                )
                tag = dict(
                    kic=k,
                    split=mode,
                    **{x: r[x] for x in ["mode", "sign", "rank", "p"]},
                )
                clean = []
                for q, t, y, sig in group:
                    away = (
                        abs((t - epoch + 0.5 * period) % period - 0.5 * period)
                        > 1.6 * width
                    )
                    x = waves(t, rate)
                    beta = np.linalg.lstsq(x[away], y[away], rcond=None)[0]
                    z = y - x @ beta
                    clean.append((q, t, z, sig))
                    parts.append(
                        dict(
                            **tag,
                            q=q,
                            n=len(t),
                            used=sum(away),
                            pdc_sine=beta[0, 0],
                            pdc_cos=beta[1, 0],
                            amplitude=np.linalg.norm(beta[:, 0]),
                            sap_sine=beta[0, 1],
                            sap_cos=beta[1, 1],
                            raw_amplitude=np.linalg.norm(beta[:, 1]),
                        )
                    )
                score = summary(group, r)
                label = "test" if mode == "check" else "train"
                np.testing.assert_allclose(float(r[label + "before"]), score)
                result = summary(clean, r)
                out.append(
                    dict(
                        **tag,
                        before=score,
                        constant=float(r[label + "after"]),
                        quarter=result,
                    )
                )
                if mode == "check" and (
                    r["mode"] == "whole" or (r["mode"] == "late" and r["rank"] == "1")
                ):
                    print(
                        host,
                        r["mode"],
                        r["sign"],
                        r["rank"],
                        np.round([score, float(r[label + "after"]), result], 2),
                    )
    write("turnwave.csv", out)
    write("turnwaveparts.csv", parts)


if __name__ == "__main__":
    main()
