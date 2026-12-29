# Multilevel PWM Spectra, Exactly

Harmonic spectra, THD and cell power sharing of a 7-level cascaded H-bridge inverter under four PWM schemes. MATLAB only, with no Simulink and no FFT.

![Line spectra](figures/fig2_line_spectra.png)

## Idea

The usual approach is a fixed-step simulation followed by an FFT. That rounds every switching edge to the time step, and the THD covers only the harmonics you chose to add up.

Here every switching angle $\theta_k$ is found by bisection to about 1e-15 rad. The output is piecewise constant with jumps $\Delta_k$, so its Fourier series is an exact sum:

$$
c_n = \frac{1}{i\,2\pi n}\sum_k \Delta_k\, e^{-in\theta_k}
$$

The RMS is exact too, so the THD includes every harmonic.

## Terms

**PWM** (pulse-width modulation) builds a sine wave from fast switching. A sine reference is compared with triangular *carrier* waves, and each crossing switches the inverter. The four schemes differ only in how the carriers are arranged:

| Scheme | Carrier arrangement |
|---|---|
| **PS** (phase-shifted) | Same height, shifted in time from cell to cell |
| **IPD** (in-phase disposition) | Stacked vertically, all in step |
| **POD** (phase opposition disposition) | Stacked, those above zero opposite to those below |
| **APOD** (alternate phase opposition disposition) | Stacked, each one opposite to its neighbours |

Two numbers measure how far the output is from a pure sine (lower is better), where $V_n$ is the amplitude of harmonic $n$:

- **THD** (total harmonic distortion): all the unwanted harmonics relative to the fundamental, $\sqrt{\sum_{n\ge2} V_n^2}\,/\,V_1$.
- **WTHD** (weighted THD): the same, with each harmonic divided by its order, $\sqrt{\sum_{n\ge2} (V_n/n)^2}\,/\,V_1$. Motors and filters smooth out high frequencies, so this better reflects the distortion left in the current.

## Results (3 cells, modulation index 0.9, carrier ratio 15)

| Scheme | Line THD | WTHD | Power share per cell | Transitions per cycle |
|---|---|---|---|---|
| Phase-shifted (PS) | 18.38 % | 0.170 % | 33 / 33 / 33 % | 180 |
| Level-shifted, IPD | 12.01 % | 0.628 % | 46 / 39 / 15 % | 28 |
| Level-shifted, APOD | 16.89 % | 1.272 % | 46 / 39 / 15 % | 28 |
| Level-shifted, POD | 19.73 % | 2.614 % | 46 / 39 / 15 % | 28 |

- **PS** has no harmonics below the first carrier group, and its cells share power equally.
- **IPD** has the lowest THD but leaks 5th and 7th harmonics and loads the cells unevenly. Given the same number of transitions as PS (184 vs 180), its WTHD drops to 0.086 %, half that of PS.
- **Truncated THD misleads.** For PS, adding harmonics up to n = 50 reports 0.00 %. The true value is 18.38 %.

![FFT vs exact](figures/fig4_fft_vs_exact.png)

## Run it

MATLAB R2019b or newer, no toolboxes.

```matlab
r = chb_analyze(3, 0.9, 15, 'PS');   % cells, modulation index, carrier ratio, scheme
r.thd_line, r.power_share
make_figures                         % every figure and number above
run_tests                            % 5 checks
```

| File | What it does |
|---|---|
| `make_figures.m` | Plot code: recreates every image in `figures/` |
| `run_tests.m` | Checks the code against known answers |
| `chb_analyze.m` | Switching angles, spectra, THD, power sharing |
| `piecewise_fourier.m` | Exact Fourier coefficients from the edges |

**Checked against:** a brute-force FFT on 2²⁰ points that shares no PWM code, and the known PS-PWM fundamental.

**Limits:** ideal switches (no dead time), natural sampling, modulation index below 1.

A personal project, rewritten from my own power-electronics work to log my code in a cleaner form.
