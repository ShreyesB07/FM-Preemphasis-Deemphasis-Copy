"""
Project B: FM communication link with pre-emphasis / de-emphasis (complex baseband simulation)

Chain:  m(t) -> [pre-emphasis] -> FM modulator -> AWGN channel -> FM discriminator
             -> [de-emphasis] -> LPF(W) -> recovered message

Run:  python fm_preemphasis_sim.py      (needs numpy, scipy, matplotlib)
Outputs: fig1..fig5 PNGs + printed results table.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import welch

rng = np.random.default_rng(1)

# ---------------- parameters ----------------
fs   = 480e3          # sample rate (Hz)
W    = 15e3           # message bandwidth (Hz)
df   = 75e3           # peak frequency deviation (Hz)  -> beta = df/W = 5
tau  = 75e-6          # emphasis time constant (s); 75 us (US/India FM broadcast), 50 us (EU)
T    = 0.2            # duration (s)
N    = int(fs * T)
t    = np.arange(N) / fs
f    = np.fft.fftfreq(N, 1 / fs)

# ---------------- helpers ----------------
def fft_filter(x, H):
    return np.real(np.fft.ifft(np.fft.fft(x) * H))

def lpf(x, fc=W):
    return fft_filter(x, (np.abs(f) <= fc).astype(float))

def pre_emph(x, tau=tau):    # H(f) = 1 + j 2 pi f tau
    return fft_filter(x, 1 + 1j * 2 * np.pi * f * tau)

def de_emph(x, tau=tau):     # H(f) = 1 / (1 + j 2 pi f tau)
    return fft_filter(x, 1 / (1 + 1j * 2 * np.pi * f * tau))

def fm_mod(m, dev):
    """Normalised message |m|<=1 -> complex baseband FM with peak deviation dev."""
    phase = 2 * np.pi * dev * np.cumsum(m) / fs
    return np.exp(1j * phase)

def fm_demod(r, dev):
    d = np.angle(r[1:] * np.conj(r[:-1])) * fs / (2 * np.pi * dev)
    return np.concatenate(([d[0]], d))

def add_awgn(s, cnr_db):
    """CNR defined in the message bandwidth W; carrier power = 1."""
    cnr = 10 ** (cnr_db / 10)
    sigma2 = fs / (W * cnr)               # total complex noise power over fs
    n = np.sqrt(sigma2 / 2) * (rng.standard_normal(len(s)) + 1j * rng.standard_normal(len(s)))
    return s + n

def snr_db(ref, y):
    return 10 * np.log10(np.mean(ref ** 2) / np.mean((y - ref) ** 2))

def occupied_bw(s, frac=0.99):
    P = np.abs(np.fft.fftshift(np.fft.fft(s))) ** 2
    fr = np.fft.fftshift(f)
    c = np.cumsum(P) / P.sum()
    return fr[np.searchsorted(c, (1 + frac) / 2)] - fr[np.searchsorted(c, (1 - frac) / 2)]

# ---------------- message: audio-like multitone with falling spectrum ----------------
tones = [(1e3, 1.0), (3e3, 0.5), (6e3, 0.3), (10e3, 0.2), (14e3, 0.12)]
m = sum(a * np.sin(2 * np.pi * fk * t) for fk, a in tones)
m = m / np.max(np.abs(m))

def link(m, cnr_db, use_emph, dev=df, tau=tau, noise=True):
    """Return recovered message. Peak of transmitted signal is re-normalised so the
    frequency deviation (hence bandwidth) is identical with and without emphasis."""
    if use_emph:
        x = pre_emph(m, tau)
        g = np.max(np.abs(x))
        x = x / g
    else:
        x, g = m, 1.0
    s = fm_mod(x, dev)
    r = add_awgn(s, cnr_db) if noise else s
    y = fm_demod(r, dev)
    if use_emph:
        y = de_emph(y, tau) * g
    return lpf(y), s

# ---------------- Fig 1: time-domain / back-to-back check ----------------
y_clean, _ = link(m, 0, True, noise=False)
y_clean_ne, _ = link(m, 0, False, noise=False)
x_pre = pre_emph(m); x_pre_n = x_pre / np.max(np.abs(x_pre))
fig, ax = plt.subplots(3, 1, figsize=(9, 7), sharex=True)
k = slice(0, int(1e-3 * fs))
ax[0].plot(t[k] * 1e3, m[k]); ax[0].set_title("Message m(t)")
ax[1].plot(t[k] * 1e3, x_pre_n[k]); ax[1].set_title("Pre-emphasised (peak-normalised)")
ax[2].plot(t[k] * 1e3, m[k], label="original"); ax[2].plot(t[k] * 1e3, y_clean[k], "--", label="recovered (noise-free, with emphasis)")
ax[2].legend(); ax[2].set_xlabel("time (ms)")
plt.tight_layout(); plt.savefig("fig1_time_domain.png", dpi=130); plt.close()
print(f"Noise-free back-to-back SNR: with emphasis {snr_db(m, y_clean):.1f} dB, without {snr_db(m, y_clean_ne):.1f} dB")

# ---------------- Fig 2: spectra and bandwidth ----------------
cnr0 = 25
_, s_ne = link(m, cnr0, False)
_, s_pe = link(m, cnr0, True)
def psd_db(s):
    fr, P = welch(s, fs, nperseg=8192, return_onesided=False)
    i = np.argsort(fr); return fr[i] / 1e3, 10 * np.log10(P[i] / P.max())
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for s, lab in [(s_ne, "no emphasis"), (s_pe, "with pre-emphasis")]:
    fr, p = psd_db(s); ax[0].plot(fr, p, label=lab, lw=0.8)
ax[0].set_xlim(-150, 150); ax[0].set_ylim(-80, 3); ax[0].set_xlabel("kHz"); ax[0].set_ylabel("dB")
ax[0].set_title("FM signal spectrum"); ax[0].legend(); ax[0].grid(alpha=.3)
fr = np.fft.fftshift(f) / 1e3
ax[1].plot(fr, 20 * np.log10(np.abs(1 + 1j * 2 * np.pi * np.fft.fftshift(f) * tau)), label="pre-emphasis")
ax[1].plot(fr, 20 * np.log10(1 / np.abs(1 + 1j * 2 * np.pi * np.fft.fftshift(f) * tau)), label="de-emphasis")
ax[1].set_xlim(0, 30); ax[1].set_xlabel("kHz"); ax[1].set_ylabel("dB"); ax[1].set_title(f"Emphasis filters, tau = {tau*1e6:.0f} us")
ax[1].legend(); ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig("fig2_spectrum.png", dpi=130); plt.close()
carson = 2 * (df + W)
print(f"Carson bandwidth = {carson/1e3:.0f} kHz | measured 99% BW: no emph {occupied_bw(s_ne)/1e3:.0f} kHz, "
      f"pre-emph {occupied_bw(s_pe)/1e3:.0f} kHz")

# ---------------- Fig 3: SNR vs CNR, with theory ----------------
cnrs = np.arange(8, 36, 2)
snr_ne, snr_pe = [], []
for c in cnrs:
    snr_ne.append(np.mean([snr_db(m, link(m, c, False)[0]) for _ in range(3)]))
    snr_pe.append(np.mean([snr_db(m, link(m, c, True)[0]) for _ in range(3)]))
snr_ne, snr_pe = np.array(snr_ne), np.array(snr_pe)

P_m = np.mean(m ** 2)                                   # message power (peak = 1)
th_ne = 10 * np.log10(3 * (df / W) ** 2 * P_m * 10 ** (cnrs / 10))   # SNR = 3 (df/W)^2 Pm CNR_W
f0 = 1 / (2 * np.pi * tau); r = W / f0
I = r ** 3 / (3 * (r - np.arctan(r)))                   # de-emphasis improvement (flat-spectrum message)
th_pe_flat = th_ne + 10 * np.log10(I)

plt.figure(figsize=(8, 5))
plt.plot(cnrs, snr_ne, "o-", label="simulated, no emphasis")
plt.plot(cnrs, snr_pe, "s-", label="simulated, pre/de-emphasis")
plt.plot(cnrs, th_ne, "k--", label="theory, no emphasis")
plt.plot(cnrs, th_pe_flat, "r--", label=f"theory, emphasis (+{10*np.log10(I):.1f} dB, upper bound)")
plt.xlabel("CNR in message bandwidth (dB)"); plt.ylabel("output SNR (dB)"); plt.grid(alpha=.3); plt.legend()
plt.title("Output SNR vs CNR (FM threshold visible at low CNR)")
plt.tight_layout(); plt.savefig("fig3_snr_vs_cnr.png", dpi=130); plt.close()
print("\nCNR(dB) | SNR no-emph | SNR emph | gain | theory no-emph")
for c, a, b, th in zip(cnrs, snr_ne, snr_pe, th_ne):
    print(f"{c:7d} | {a:11.1f} | {b:8.1f} | {b-a:4.1f} | {th:6.1f}")
print(f"Theoretical de-emphasis improvement (flat-spectrum message): {10*np.log10(I):.1f} dB")

# ---------------- Fig 4: output noise PSD (parabolic noise & its shaping) ----------------
Z = np.zeros(N)
def noise_only(use_emph):
    s = fm_mod(Z, df); r_ = add_awgn(s, 20); y = fm_demod(r_, df)
    return de_emph(y) if use_emph else y
plt.figure(figsize=(8, 4.5))
for e, lab in [(False, "discriminator output (no de-emphasis)"), (True, "after de-emphasis")]:
    fr_, P = welch(noise_only(e), fs, nperseg=4096)
    plt.semilogy(fr_ / 1e3, P, label=lab)
plt.xlim(0, 30); plt.axvline(W / 1e3, color="gray", ls=":"); plt.xlabel("kHz"); plt.ylabel("noise PSD")
plt.title("Output noise PSD: parabolic rise vs de-emphasised"); plt.legend(); plt.grid(alpha=.3, which="both")
plt.tight_layout(); plt.savefig("fig4_noise_psd.png", dpi=130); plt.close()

# ---------------- Fig 5: parameter variation (deviation & tau) ----------------
devs = np.array([15e3, 30e3, 50e3, 75e3, 100e3])
a_ne, a_pe, bw = [], [], []
for d in devs:
    a_ne.append(snr_db(m, link(m, 20, False, dev=d)[0]))
    a_pe.append(snr_db(m, link(m, 20, True, dev=d)[0]))
    bw.append(occupied_bw(link(m, 20, False, dev=d, noise=False)[1]) / 1e3)
taus = np.array([25e-6, 50e-6, 75e-6, 100e-6, 150e-6])
t_snr = [snr_db(m, link(m, 20, True, tau=tt)[0]) for tt in taus]

fig, ax = plt.subplots(1, 3, figsize=(15, 4))
ax[0].plot(devs / 1e3, a_ne, "o-", label="no emphasis"); ax[0].plot(devs / 1e3, a_pe, "s-", label="emphasis")
ax[0].set_xlabel("peak deviation (kHz)"); ax[0].set_ylabel("SNR (dB) @ CNR=20 dB"); ax[0].legend(); ax[0].grid(alpha=.3)
ax[0].set_title("SNR vs deviation (trade: bandwidth)")
ax[1].plot(devs / 1e3, bw, "o-", label="measured 99% BW"); ax[1].plot(devs / 1e3, 2 * (devs + W) / 1e3, "k--", label="Carson")
ax[1].set_xlabel("peak deviation (kHz)"); ax[1].set_ylabel("kHz"); ax[1].legend(); ax[1].grid(alpha=.3); ax[1].set_title("Bandwidth vs deviation")
ax[2].plot(taus * 1e6, t_snr, "d-"); ax[2].set_xlabel("tau (us)"); ax[2].set_ylabel("SNR (dB)"); ax[2].grid(alpha=.3)
ax[2].set_title("SNR vs emphasis time constant")
plt.tight_layout(); plt.savefig("fig5_parameter_variation.png", dpi=130); plt.close()

# per-tone high-frequency SNR benefit (shows where the gain comes from)
print("\nPer-tone output SNR at CNR=20 dB (dB):")
y_ne = link(m, 20, False)[0]; y_pe = link(m, 20, True)[0]
for fk, a in tones:
    ref = a * np.sin(2 * np.pi * fk * t) / np.max(np.abs(sum(aa*np.sin(2*np.pi*ff*t) for ff, aa in tones)))
    sel = (np.abs(f) > fk - 300) & (np.abs(f) < fk + 300)
    def tone_snr(y):
        E = fft_filter(y - m, sel.astype(float))      # noise power in a narrow band around the tone
        return 10 * np.log10(np.mean(ref ** 2) / np.mean(E ** 2))
    print(f"  {fk/1e3:4.0f} kHz: no emph {tone_snr(y_ne):5.1f} | emph {tone_snr(y_pe):5.1f}")
print("\nSaved: fig1_time_domain.png fig2_spectrum.png fig3_snr_vs_cnr.png fig4_noise_psd.png fig5_parameter_variation.png")
