"""Compare alternative local polynomial fits without changing R58 timing."""

from pixel108 import read, test, P, E, D, np, report


def main():
    data = list(read())
    for wing, deg in [(0.55, 2), (0.42, 2), (0.8, 2), (0.8, 3)]:

        def sample(offset):
            return test(data, offset, deg=deg, wing=wing)

        a = sample(0)
        clean = a[~np.isin(a[:, 0], [0, 4])]
        print("wing,degree", wing, deg)
        print("total depths", clean[:, 2].round(1))
        report(clean)
        if wing == 0.55:
            print(clean.round(1))
            report(
                test(
                    list(read(10.04556377)),
                    0,
                    3.2027 / 24,
                    10.04556377,
                    129.09371,
                    deg=deg,
                    wing=wing,
                )
            )
        controls = [sample(o) for o in np.linspace(1, P - 1, 1500)]
        means = np.array(
            [np.mean(z[:, 2:], axis=0) for z in controls if len(z) >= len(clean)]
        )
        target = clean[:, 2:].mean(0)
        print(
            "comparable, greater, opposite",
            len(means),
            sum(means >= target),
            sum(means <= -target),
            flush=True,
        )


if __name__ == "__main__":
    main()
