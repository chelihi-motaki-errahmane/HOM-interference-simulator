"""hom_analysis.py -- extended analysis for the HOM report (imports hom_simulation.py).
Produces fig1..fig4 and results.json."""
import json, os, warnings; warnings.filterwarnings("ignore")
os.makedirs("figures", exist_ok=True); os.makedirs("results", exist_ok=True)
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import perceval as pcvl, qutip as qt
from hom_simulation import coincidence_probability, visibility, perceval_check

plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": .25, "figure.dpi": 130})
R = {}
delays = np.linspace(-5, 5, 401)

# ---------- 1. dip, Gaussian fits, analytic check ----------
def model(t, V, w): return 0.5 * (1 - V * np.exp(-t**2 / (2 * w**2)))
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
R["fits"] = {}
for I, c in zip((1.0, 0.9, 0.5), ("tab:blue", "tab:orange", "tab:green")):
    p = coincidence_probability(delays, indist=I)
    (V, w), _ = curve_fit(model, delays, p, p0=(0.8, 1.2))
    fwhm = 2 * np.sqrt(2 * np.log(2)) * abs(w)
    R["fits"][str(I)] = {"P_min": float(p.min()), "V_direct": float(visibility(p.min())),
                         "V_fit": float(V), "w_fit": float(abs(w)), "FWHM_fit": float(fwhm)}
    ax[0].plot(delays, p, c=c, lw=2.5, label=f"I = {I}: V = {V:.3f}, FWHM = {fwhm:.2f}")
    ax[0].plot(delays, model(delays, V, w), "k--", lw=.8)
ax[0].axhline(.5, c="gray", ls="--", lw=1)
ax[0].set_xlabel(r"delay $\tau$ (units of $\sigma_t$)"); ax[0].set_ylabel("coincidence probability")
ax[0].set_title("Simulated HOM dip (dashed: Gaussian fits)"); ax[0].legend(fontsize=8, loc="lower right"); ax[0].set_ylim(0, .56)
# analytic overlap^2 = exp(-tau^2/(4 sigma^2)) and width scaling with pulse duration
dev = np.max(np.abs(coincidence_probability(delays) - 0.5 * (1 - np.exp(-delays**2 / 4))))
R["max_dev_numeric_vs_analytic"] = float(dev)
sig = np.array([0.5, 1, 2, 4]); fw = []
for s in sig:
    d = np.linspace(-8 * s, 8 * s, 801); p = coincidence_probability(d, sigma_t=s)
    (V, w), _ = curve_fit(model, d, p, p0=(1, 1.2 * s)); fw.append(2 * np.sqrt(2 * np.log(2)) * abs(w))
fw = np.array(fw); R["FWHM_vs_sigma"] = {"sigma": sig.tolist(), "FWHM": fw.tolist(),
                                          "FWHM/sigma": (fw / sig).tolist(), "theory_4sqrt(ln2)": float(4 * np.sqrt(np.log(2)))}
ax[1].plot(sig, fw, "o", c="tab:purple", label="fit of simulated dips")
ax[1].plot(sig, 4 * np.sqrt(np.log(2)) * sig, "k--", label=r"theory: $4\sqrt{\ln2}\,\sigma_t$")
ax[1].set_xlabel(r"pulse duration $\sigma_t$"); ax[1].set_ylabel("dip FWHM"); ax[1].legend()
ax[1].set_title("Dip width measures the photon coherence time")
fig.tight_layout(); fig.savefig("figures/fig1_dip_and_fits.png"); plt.close(fig)
print("1 done", dev)

# ---------- 2. visibility vs indistinguishability: NumPy vs Perceval ----------
Is = np.linspace(0, 1, 11)
Vn = np.array([visibility(coincidence_probability(np.array([0.0]), indist=I)[0]) for I in Is])
P11 = np.array([perceval_check(I) for I in Is])
Vp = 1 - 2 * P11
R["V_vs_I"] = {"I": Is.tolist(), "V_numpy": Vn.tolist(), "V_perceval": Vp.tolist(), "P11_perceval": P11.tolist(),
               "max_dev_perceval_vs_(1-I)/2": float(np.max(np.abs(P11 - (1 - Is) / 2)))}
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(Is, Is, "k--", label="V = I (theory)")
ax[0].plot(Is, Vn, "o", c="tab:blue", label="NumPy wave-packet model")
ax[0].plot(Is, Vp, "s", c="tab:red", ms=5, label="Perceval")
ax[0].axhline(.5, c="gray", ls=":"); ax[0].text(.02, .52, "classical limit 50 %", fontsize=8, color="gray")
ax[0].set_xlabel("indistinguishability I"); ax[0].set_ylabel("HOM visibility V"); ax[0].legend(); ax[0].set_title("Visibility = indistinguishability")
ax[1].plot(Is, (1 - Is) / 2, "k--", label=r"$P(1,1)=(1-I)/2$")
ax[1].plot(Is, P11, "s", c="tab:red", label="Perceval")
ax[1].set_xlabel("I"); ax[1].set_ylabel("P(1,1) at zero delay"); ax[1].legend(); ax[1].set_title("Coincidence probability")
fig.tight_layout(); fig.savefig("figures/fig2_visibility.png"); plt.close(fig)
print("2 done", R["V_vs_I"]["max_dev_perceval_vs_(1-I)/2"])

# ---------- 3. realism: beam-splitter ratio and loss ----------
def p11_bs(r, I, T=1.0):
    nm = pcvl.NoiseModel(indistinguishability=I, transmittance=T)
    proc = pcvl.Processor("SLOS", pcvl.BS(pcvl.BS.r_to_theta(r)), nm)
    proc.with_input(pcvl.BasicState([1, 1])); proc.min_detected_photons_filter(2)
    out = pcvl.algorithm.Sampler(proc).probs()
    s = pcvl.BasicState([1, 1]); return out["results"][s] if s in out["results"] else 0.0, out["global_perf"]
rs = np.array([0.5, 0.45, 0.4, 0.35, 0.3, 0.2])
Vbs = []
for r in rs:
    p1, _ = p11_bs(r, 1.0); p0, _ = p11_bs(r, 0.0); Vbs.append(1 - p1 / p0)
Vbs = np.array(Vbs); Vth = 2 * rs * (1 - rs) / (rs**2 + (1 - rs)**2)
Ts = np.array([1.0, 0.8, 0.6, 0.4, 0.2])
Vl, rate = [], []
for T in Ts:
    p1, g1 = p11_bs(0.5, 0.9, T); p0, g0 = p11_bs(0.5, 0.0, T)
    Vl.append(1 - p1 / p0); rate.append(g1)
R["bs_ratio"] = {"R": rs.tolist(), "V_perceval": Vbs.tolist(), "V_theory_2RT/(R2+T2)": Vth.tolist()}
R["loss"] = {"T": Ts.tolist(), "V_perceval(I=0.9)": Vl, "two_photon_rate_perceval": rate, "T^2": (Ts**2).tolist()}
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(rs, Vth, "k--", label=r"$V=2RT/(R^2+T^2)$")
ax[0].plot(rs, Vbs, "o", c="tab:red", label="Perceval")
ax[0].set_xlabel("beam-splitter reflectivity R"); ax[0].set_ylabel("maximum HOM visibility (I = 1)")
ax[0].set_title("Imbalanced beam splitter (45:55 gives V = 0.980)"); ax[0].legend()
ax[1].plot(Ts, Vl, "o-", c="tab:blue", label="V (I = 0.9), Perceval")
ax[1].axhline(.9, c="k", ls="--", lw=.8)
ax[1].set_ylim(0, 1.05); ax[1].set_xlabel("source transmittance T"); ax[1].set_ylabel("visibility V")
a2 = ax[1].twinx(); a2.plot(Ts, rate, "s--", c="tab:green", label=r"2-photon rate (Perceval)"); a2.plot(Ts, Ts**2, "k:", label=r"$T^2$")
a2.set_ylabel("coincidence-event rate"); a2.grid(False); a2.legend(loc="lower right", fontsize=8); ax[1].legend(loc="center left", fontsize=8)
ax[1].set_title("Loss lowers the rate, not the visibility")
fig.tight_layout(); fig.savefig("figures/fig3_realism.png"); plt.close(fig)
print("3 done", Vbs[1], Vth[1])

# ---------- 4. Mach-Zehnder vs HOM ----------
phis = np.linspace(0, 2 * np.pi, 41); pm = []
for ph in phis:
    c = pcvl.Circuit(2) // pcvl.BS() // pcvl.PS(float(ph)) // pcvl.BS()
    q = pcvl.Processor("SLOS", c); q.with_input(pcvl.BasicState([1, 0]))
    res = pcvl.algorithm.Sampler(q).probs()["results"]; s = pcvl.BasicState([0, 1]); pm.append(res[s] if s in res else 0.0)
pm = np.array(pm); R["mzi_max_dev_vs_cos2"] = float(np.max(np.abs(pm - np.cos(phis / 2)**2)))
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(phis, np.cos(phis / 2)**2, "k--", label=r"$\cos^2(\varphi/2)$"); ax[0].plot(phis, pm, "o", c="tab:blue", ms=4, label="Perceval")
ax[0].set_xlabel(r"phase $\varphi$ (rad)"); ax[0].set_ylabel("P(photon in output 2)"); ax[0].legend()
ax[0].set_title("One-photon interference: Mach-Zehnder fringe (V = 1)")
ax[1].plot(delays, coincidence_probability(delays, indist=1.0), c="tab:blue", lw=2.5); ax[1].axhline(.5, c="gray", ls="--")
ax[1].set_xlabel(r"delay $\tau$ ($\sigma_t$)"); ax[1].set_ylabel("coincidence probability"); ax[1].set_title("Two-photon interference: HOM dip")
fig.tight_layout(); fig.savefig("figures/fig4_mzi_vs_hom.png"); plt.close(fig)
print("4 done", R["mzi_max_dev_vs_cos2"])

# ---------- 5. QuTiP operator-algebra check ----------
N = 4
a = qt.tensor(qt.destroy(N), qt.qeye(N)); b = qt.tensor(qt.qeye(N), qt.destroy(N))
U = (np.pi / 4 * (a.dag() * b - a * b.dag())).expm()      # real 50:50 beam splitter, a+ -> (a+ - b+)/sqrt2 up to sign convention
psi = U * qt.tensor(qt.basis(N, 1), qt.basis(N, 1))
prob = {f"|{i},{j}>": float(abs(psi.full()[i * N + j, 0])**2) for i in range(3) for j in range(3) if i + j == 2}
amp = {f"|{i},{j}>": complex(psi.full()[i * N + j, 0]) for i in range(3) for j in range(3) if i + j == 2}
R["qutip_bs"] = {"prob": prob, "amp_real": {k: float(v.real) for k, v in amp.items()}}
print(prob, R["qutip_bs"]["amp_real"])
json.dump(R, open("results/results.json", "w"), indent=1)
