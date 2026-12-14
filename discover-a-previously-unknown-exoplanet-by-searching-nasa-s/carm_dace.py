"""Find public independent radial velocity series for selected CARMENES predictions."""

from future import fetch
from external_test import nights
import numpy as np

targets = {
    "J18224+620": "GJ1227",
    "J08161+013": "GJ2066",
    "J02015+637": "GJ3126",
    "J01066+192": "LSPM J0106+1913",
    "J05415+534": "HD233153",
    "J10584-107": "LP731-76",
    "J04153-076": "GJ166C",
    "J10122-037": "AN Sex",
    "J05033-173": "LP776-46",
    "J22115+184": "Ross 271",
    "J19346+045": "BD+04 4157",
    "J09561+627": "HIP48714",
}
if __name__ == "__main__":
    for k, star in targets.items():
        try:
            d = fetch(star)
            print(
                k,
                star,
                [
                    (s.item(), len(nights(d, s)))
                    for s in sorted(set(d["instrument_name"]))
                ],
                flush=True,
            )
        except Exception as exc:
            print(k, star, str(exc)[:100], flush=True)
