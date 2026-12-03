"""
FM link, step by step:  (A) plain FM   (B) pre-emphasis + de-emphasis   (C) comparison
Same message and the SAME noise sample are used in both runs, so any difference comes only
from the emphasis filters.   Needs: numpy, scipy, matplotlib.   Run: python fm_step_by_step.py
Change the settings below to experiment.
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import welch

# ------------------------------- settings -------------------------------
fs, W   = 480e3, 15e3            # sample rate, message bandwidth (Hz)
dev     = 50e3                   # peak frequency deviation (Hz)
tau     = 75e-6                  # emphasis time constant (s)
CNR_DB  = 20                     # carrier-to-noise ratio in W (dB)
tones   = [(2e3, 1.0), (12e3, 0.2)]   # (frequency Hz, amplitude): low tone + weak high tone
T       = 0.1                    # duration (s)
# ------------------------------------------------------------------------
N = int(fs * T); t = np.arange(N) / fs; f = np.fft.fftfreq(N, 1 / fs)
f0 = 1 / (2 * np.pi * tau)
noise_unit = (np.random.default_rng(3).standard_normal(N) + 1j * np.random.default_rng(4).standard_normal(N)) / np.sqrt(2)
Hpre = 1 + 1j * 2 * np.pi * f * tau          # pre-emphasis  H = 1 + j2*pi*f*tau
Hde = 1 / Hpre                               # de-emphasis   H = 1 / (1 + j2*pi*f*tau)
LP = (np.abs(f) <= W).astype(float)          # ideal 15 kHz low-pass

def filt(x, H): return np.real(np.fft.ifft(np.fft.fft(x) * H))

m = sum(a * np.sin(2 * np.pi * fk * t) for fk, a in tones)
mx = np.max(np.abs(m)); m = m / mx           # message, peak = 1

K = int(5e-3 * fs)                     # samples trimmed from each end before measuring
def link(emph, cnr_db=CNR_DB):
    """Run the whole chain and keep every intermediate signal."""
    if emph:
        raw = filt(m, Hpre); g = np.max(np.abs(raw)); x = raw / g   # pre-emphasis, rescale to peak 1
    else:
        raw, g, x = m, 1.0, m
    s = np.exp(1j * 2 * np.pi * dev * np.cumsum(x) / fs)            # FM modulator
    r = s + np.sqrt(fs / (W * 10 ** (cnr_db / 10))) * noise_unit    # channel: add AWGN
    d = np.angle(r[1:] * np.conj(r[:-1])) * fs / (2 * np.pi * dev)  # FM discriminator
    d = np.r_[d[0], d]
    yd = filt(d, Hde) * g if emph else d                            # de-emphasis (undo scaling)
    y = filt(yd, LP)                                                # low-pass filter
    e = y - m   # 'e' = full noise signal, 'et' = same with 5 ms trimmed off each end (filter start-up edges)
    return dict(raw=raw, x=x, g=g, s=s, r=r, d=d, y=y, e=e, et=e[K:-K])

A, B = link(False), link(True)

# ------------------------------- helpers -------------------------------
C_MSG, C_A, C_B, C_N = "black", "#6b7280", "#d9622b", "#c0392b"
def psd(x, nper=4096):
    cplx = np.iscomplexobj(x)
    fr, P = welch(x, fs, nperseg=nper, return_onesided=not cplx)
    if cplx: fr, P = np.fft.fftshift(fr), np.fft.fftshift(P)
    return fr / 1e3, 10 * np.log10(P + 1e-20)
def zoom(t1=2e-3): return slice(K, K + int(t1 * fs))      # 2 ms window, after start-up edge
def tplot(ax, series, title, ylabel="amplitude", sl=None):
    sl = sl or zoom()
    for y, lab, c, lw in series: ax.plot(t[sl] * 1e3, y[sl], color=c, lw=lw, label=lab)
    ax.set_title(title, loc="left", fontsize=10); ax.set_xlabel("time (ms)"); ax.set_ylabel(ylabel)
    ax.legend(fontsize=8, loc="upper right"); ax.grid(alpha=.3)
def splot(ax, series, title, rf=False):
    for x, lab, c in series:
        fr, p = psd(x); ax.plot(fr, p, color=c, lw=1, label=lab)
    ax.set_xlim((-150, 150) if rf else (0, 20)); ax.set_xlabel("frequency (kHz)"); ax.set_ylabel("dB")
    ax.set_title(title, loc="left", fontsize=10); ax.legend(fontsize=8, loc="upper right"); ax.grid(alpha=.3)
    if not rf: ax.axvline(W / 1e3, color="gray", ls=":")
def rms(x): return np.sqrt(np.mean(x ** 2))
def snr(e): return 10 * np.log10(np.mean(m[K:-K] ** 2) / np.mean(e ** 2))
def tone_snr(e, fk, a):
    n = len(e); E = np.fft.fft(e); band = np.abs(np.abs(np.fft.fftfreq(n, 1 / fs)) - fk) <= 500
    Pn = np.sum(np.abs(E[band]) ** 2) / n ** 2          # noise power in a 1 kHz band around the tone
    return 10 * np.log10((a / mx) ** 2 / 2 / Pn)
cz = slice(K, K + int(0.2e-3 * fs))                          # 0.2 ms zoom for the RF-like signal

# ------------------------- Figure A: plain FM ---------------------------
fig, ax = plt.subplots(6, 2, figsize=(13, 17)); fig.suptitle("A. Plain FM (no emphasis), step by step", fontsize=14, y=0.995)
tplot(ax[0, 0], [(m, "message m(t)", C_MSG, 1.5)], "Step 1: message m(t)")
splot(ax[0, 1], [(m, "message", C_MSG)], "Step 1 spectrum: two tones (2 kHz and 12 kHz)")
tplot(ax[1, 0], [(dev * m / 1e3, "instantaneous frequency", C_A, 1.5)], "Step 2: FM modulator - carrier frequency follows m(t)", "frequency offset (kHz)")
splot(ax[1, 1], [(A["s"], "FM signal", C_A)], "Step 2 spectrum: bandwidth about 2(df+W)", rf=True)
tplot(ax[2, 0], [(A["s"].real, "transmitted Re{s}", C_A, 1.5), (A["r"].real, "received Re{r} = s + noise", C_N, 1)], "Step 3: channel adds noise (0.2 ms zoom)", sl=cz)
splot(ax[2, 1], [(A["s"], "before channel", C_A), (A["r"], "after channel (noise floor appears)", C_N)], "Step 3 spectrum", rf=True)
tplot(ax[3, 0], [(m, "original m(t)", C_MSG, 1.5), (A["d"], "demodulator output", C_N, .8)], "Step 4: FM demodulator output (message + noise)")
splot(ax[3, 1], [(A["d"], "demodulator output", C_N)], "Step 4 spectrum: noise RISES with frequency (~f^2)")
tplot(ax[4, 0], [(m, "original", C_MSG, 1.5), (A["y"], "recovered (after 15 kHz low-pass)", C_A, 1)], "Step 5: low-pass filter -> recovered message")
splot(ax[4, 1], [(A["y"], "recovered", C_A)], "Step 5 spectrum")
tplot(ax[5, 0], [(A["e"], f"noise = recovered - original (RMS {rms(A['et']):.4f})", C_N, .8)], "Step 6: the noise itself")
splot(ax[5, 1], [(A["et"], "noise spectrum", C_N)], f"Step 6 spectrum.  Output SNR = {snr(A['et']):.1f} dB")
plt.tight_layout(); plt.savefig("figA_plain_fm.png", dpi=110)

# --------------------- Figure B: pre-emphasis + de-emphasis ---------------------
fig, ax = plt.subplots(7, 2, figsize=(13, 20)); fig.suptitle("B. FM with pre-emphasis and de-emphasis, step by step", fontsize=14, y=0.996)
tplot(ax[0, 0], [(m, "message m(t)", C_MSG, 1.5)], "Step 1: same message m(t)")
splot(ax[0, 1], [(m, "message", C_MSG)], "Step 1 spectrum")
tplot(ax[1, 0], [(m, "original m(t)", C_MSG, 1.2), (B["x"], f"after pre-emphasis (rescaled /{B['g']:.2f})", C_B, 1.5)], "Step 2: PRE-EMPHASIS (just before modulator) boosts the high tone")
splot(ax[1, 1], [(m, "before", C_MSG), (B["x"], "after pre-emphasis", C_B)], "Step 2 spectrum: 12 kHz tone is lifted relative to 2 kHz")
tplot(ax[2, 0], [(dev * B["x"] / 1e3, "instantaneous frequency", C_B, 1.5)], "Step 3: FM modulator - same peak deviation as plain FM", "frequency offset (kHz)")
splot(ax[2, 1], [(A["s"], "plain FM", C_A), (B["s"], "with pre-emphasis", C_B)], "Step 3 spectrum: bandwidth is unchanged", rf=True)
tplot(ax[3, 0], [(B["s"].real, "transmitted Re{s}", C_B, 1.5), (B["r"].real, "received Re{r} (same noise sample)", C_N, 1)], "Step 4: channel adds the SAME noise (0.2 ms zoom)", sl=cz)
splot(ax[3, 1], [(B["s"], "before channel", C_B), (B["r"], "after channel", C_N)], "Step 4 spectrum", rf=True)
tplot(ax[4, 0], [(B["x"], "pre-emphasised x(t)", C_B, 1.5), (B["d"], "demodulator output", C_N, .8)], "Step 5: FM demodulator output (still pre-emphasised + noise)")
splot(ax[4, 1], [(B["d"], "demodulator output", C_N)], "Step 5 spectrum: same f^2 noise, but 12 kHz tone is higher above it")
tplot(ax[5, 0], [(m, "original", C_MSG, 1.5), (B["y"], "recovered", C_B, 1)], "Step 6: DE-EMPHASIS (just after demodulator) + low-pass -> recovered")
splot(ax[5, 1], [(B["y"], "recovered", C_B)], "Step 6 spectrum: tones back at original level, noise cut at high f")
tplot(ax[6, 0], [(B["e"], f"noise = recovered - original (RMS {rms(B['et']):.4f})", C_N, .8)], "Step 7: the noise itself")
splot(ax[6, 1], [(B["et"], "noise spectrum", C_N)], f"Step 7 spectrum.  Output SNR = {snr(B['et']):.1f} dB")
plt.tight_layout(); plt.savefig("figB_with_emphasis.png", dpi=110)

# ----------------------------- Figure C: comparison -----------------------------
fig, ax = plt.subplots(2, 3, figsize=(17, 9)); fig.suptitle("C. Comparison: plain FM vs pre-/de-emphasis (same message, same noise)", fontsize=14)
tplot(ax[0, 0], [(A["e"], f"plain FM, RMS {rms(A['et']):.4f}", C_A, .9), (B["e"], f"with emphasis, RMS {rms(B['et']):.4f}", C_B, .9)], "(a) Noise in the recovered signal (time)", "error")
fa, pa = psd(A["et"]); fb, pb = psd(B["et"])
ax[0, 1].plot(fa, pa, C_A, label="plain FM"); ax[0, 1].plot(fb, pb, C_B, label="with emphasis")
ax[0, 1].fill_between(fa, pb, pa, where=(pb < pa) & (fa <= 15), color="green", alpha=.25, label="noise removed")
ax[0, 1].set_xlim(0, 20); ax[0, 1].set_title("(b) Noise spectrum at the output", loc="left", fontsize=10)
ax[0, 1].set_xlabel("frequency (kHz)"); ax[0, 1].set_ylabel("dB"); ax[0, 1].legend(fontsize=8); ax[0, 1].grid(alpha=.3)
names = [f"{tones[0][0]/1e3:g} kHz\n(low tone)", f"{tones[1][0]/1e3:g} kHz\n(high tone)", "whole\nsignal"]
sa = [tone_snr(A["et"], fk, a) for fk, a in tones] + [snr(A["et"])]
sb = [tone_snr(B["et"], fk, a) for fk, a in tones] + [snr(B["et"])]
xx = np.arange(3); ax[0, 2].bar(xx - .2, sa, .4, color=C_A, label="plain FM"); ax[0, 2].bar(xx + .2, sb, .4, color=C_B, label="with emphasis")
for i in range(3):
    ax[0, 2].text(i - .2, sa[i] + .5, f"{sa[i]:.1f}", ha="center", fontsize=8); ax[0, 2].text(i + .2, sb[i] + .5, f"{sb[i]:.1f}", ha="center", fontsize=8)
ax[0, 2].set_xticks(xx); ax[0, 2].set_xticklabels(names); ax[0, 2].set_ylabel("SNR (dB)"); ax[0, 2].legend(fontsize=8)
ax[0, 2].set_title("(c) Output SNR per tone and overall", loc="left", fontsize=10); ax[0, 2].grid(alpha=.3, axis="y")
cn = np.arange(10, 32, 2); sA = [snr(link(False, c)["et"]) for c in cn]; sB = [snr(link(True, c)["et"]) for c in cn]
ax[1, 0].plot(cn, sA, "o-", color=C_A, label="plain FM"); ax[1, 0].plot(cn, sB, "s-", color=C_B, label="with emphasis")
ax[1, 0].set_xlabel("CNR (dB)"); ax[1, 0].set_ylabel("output SNR (dB)"); ax[1, 0].legend(fontsize=8); ax[1, 0].grid(alpha=.3)
ax[1, 0].set_title("(d) Output SNR vs channel quality", loc="left", fontsize=10)
m15 = fa <= 15; red = pa - pb
ax[1, 1].plot(fa[m15], red[m15], color="green", label="measured noise reduction")
th = 10 * np.log10(1 + (fa / (f0 / 1e3)) ** 2) - 20 * np.log10(B["g"])
ax[1, 1].plot(fa[m15], th[m15], "k--", label="theory: 10log(1+(f/f0)^2) - 20log(g)"); ax[1, 1].axhline(0, color="gray", lw=.8)
ax[1, 1].set_xlabel("frequency (kHz)"); ax[1, 1].set_ylabel("dB (plain minus emphasis)"); ax[1, 1].legend(fontsize=8); ax[1, 1].grid(alpha=.3)
ax[1, 1].set_title("(e) How much noise de-emphasis removes, by frequency", loc="left", fontsize=10)
ax[1, 2].axis("off")
rows = [("", "plain FM", "emphasis"), ("Noise RMS", f"{rms(A['et']):.4f}", f"{rms(B['et']):.4f}"),
        ("Overall SNR (dB)", f"{sa[2]:.1f}", f"{sb[2]:.1f}"), (f"Low tone SNR (dB)", f"{sa[0]:.1f}", f"{sb[0]:.1f}"),
        (f"High tone SNR (dB)", f"{sa[1]:.1f}", f"{sb[1]:.1f}"), ("Peak deviation (kHz)", f"{dev/1e3:g}", f"{dev/1e3:g}"),
        ("Carson bandwidth (kHz)", f"{2*(dev+W)/1e3:g}", f"{2*(dev+W)/1e3:g}")]
tb = ax[1, 2].table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="center"); tb.scale(1, 1.8); tb.auto_set_font_size(False); tb.set_fontsize(10)
ax[1, 2].set_title("(f) Summary", loc="left", fontsize=10)
plt.tight_layout(); plt.savefig("figC_comparison.png", dpi=110)

print(f"CNR = {CNR_DB} dB, deviation = {dev/1e3:g} kHz, tau = {tau*1e6:g} us, rescale factor g = {B['g']:.2f}")
for r_ in rows[1:]: print(f"{r_[0]:26s} {r_[1]:>10s} {r_[2]:>10s}")
plt.show()
