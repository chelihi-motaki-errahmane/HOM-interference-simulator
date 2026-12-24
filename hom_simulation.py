"""Hong-Ou-Mandel (HOM) interference: two simulations of the same physics.
1) Pure NumPy: Gaussian photon wave packets with a variable delay.
2) Perceval: a quantum photonics framework (checks the NumPy result).
"""
import os
import numpy as np
os.makedirs("figures", exist_ok=True); os.makedirs("results", exist_ok=True)
import matplotlib.pyplot as plt


def coincidence_probability(delays, sigma_t=1.0, indist=1.0, n=4001):
    """P(one photon in each output port) of a 50:50 beam splitter.
    P = 1/2 * (1 - indist * |overlap of the two wave packets|^2)."""
    t = np.linspace(-12 * sigma_t, 12 * sigma_t, n)
    dt = t[1] - t[0]
    def packet(shift):
        f = np.exp(-(t - shift) ** 2 / (4 * sigma_t ** 2))
        return f / np.sqrt(np.sum(f ** 2) * dt)      # normalised amplitude
    phi1 = packet(0.0)
    out = []
    for d in delays:
        overlap = np.sum(phi1 * packet(d)) * dt
        out.append(0.5 * (1 - indist * overlap ** 2))
    return np.array(out)


def visibility(p_min, p_max=0.5):
    """V = 1 - P_min / P_classical, with P_classical = 1/2."""
    return 1 - p_min / p_max


def perceval_check(indist):
    """P(1,1) from Perceval for given indistinguishability (needs perceval-quandela)."""
    import perceval as pcvl
    proc = pcvl.Processor("SLOS", pcvl.BS(), pcvl.NoiseModel(indistinguishability=indist))
    proc.with_input(pcvl.BasicState([1, 1]))
    proc.min_detected_photons_filter(2)
    res = pcvl.algorithm.Sampler(proc).probs()["results"]
    return res[pcvl.BasicState([1, 1])] if pcvl.BasicState([1, 1]) in res else 0.0


if __name__ == "__main__":
    delays = np.linspace(-5, 5, 401)            # in units of sigma_t
    plt.figure(figsize=(7, 4.2))
    for I in (1.0, 0.9, 0.5):
        p = coincidence_probability(delays, indist=I)
        plt.plot(delays, p, lw=2.5, label=f"indistinguishability = {I}  (V = {visibility(p.min()):.2f})")
    plt.axhline(0.5, color="gray", ls="--", lw=1)
    plt.xlabel("Delay between the photons (units of pulse duration)")
    plt.ylabel("Coincidence probability")
    plt.title("Simulated Hong-Ou-Mandel dip")
    plt.ylim(0, 0.6); plt.legend(loc="lower right", fontsize=8); plt.tight_layout()
    plt.savefig("figures/hom_dip.png", dpi=200)
    try:
        for I in (1.0, 0.9, 0.0):
            print(f"Perceval, indistinguishability {I}: P(1,1) = {perceval_check(I):.3f}")
    except ImportError:
        print("Perceval not installed: pip install perceval-quandela")
