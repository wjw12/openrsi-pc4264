"""Reproduce Zhu et al., arXiv:2008.00145, pp. 3-4, Table II."""
gamma_mu = 85.156e7  # rad / (s T)
gamma_o = -3.6279e7

if __name__ == "__main__":
    for name, gamma, printed in (
        ("63Cu", 7.1088e7, 7.0), ("137Ba", 2.988e7, 1.2),
        ("17O", gamma_o, 1.8), ("89Y", -1.3155e7, 0.2),
    ):
        estimate = 1000 * (gamma / gamma_mu)**2
        print(f"{name:5} {estimate:.7f} /s (printed {printed:.1f})")
        assert round(estimate, 1) == printed
    print("Table II PASS")
