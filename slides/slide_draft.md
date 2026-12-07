# Why does FTCS still look stable at $r=0.51$?

*Interim presentation · MTH321 Project 3 · 21 slides*

> This is a progress report. Quoted lines reserve space for figures or give a speaking cue. The deck uses the saved numerical results. Slide 11 presents the prediction before slide 12 shows the measured outcome. The [code plan](../notes/code_addition_plan.md) covers the full experiments.

---

## 01 · Why is FTCS still "stable" at $r=0.51$?

**Comparing FTCS, BTCS and Crank–Nicolson for the heat equation**

Work so far · [Team members]

> Open with the puzzle. We expect trouble above one half. What would we have to put into the rod to see it?

---

## 02 · Start with a rod that cools in a known way

$$
u_t=\kappa u_{xx},\quad 0<x<1,\quad 0<t\le T,
\qquad u(0,t)=u(1,t)=0.
$$

Start with $u(x,0)=\sin(\pi x)$. Since $u_{xx}=-\pi^2u$ for this profile,

$$
u_{\rm ex}(x,t)=e^{-\kappa\pi^2t}\sin(\pi x).
$$

The rod cools without changing shape. We use $\kappa=1$ in the experiments.

> **Figure 1.** Three exact profiles on the same axes. Leave the initial sine visible. We will come back to the significance of its shape.

---

## 03 · Three methods differ in when they measure curvature

Use $x_j=jh$, $h=1/N$, $j=0,\ldots,N$. The end values are fixed, leaving $N-1$ interior temperatures. Write $U_j^n\approx u(x_j,n\Delta t)$.

A point hotter than the average of its neighbours cools. To advance one step, which curvature should we use?

| Method | Curvature used over the step |
|---|---|
| FTCS, forward Euler | At the current time |
| BTCS, backward Euler | At the next time |
| Crank–Nicolson (CN) | Average of the two endpoint curvatures |

> **Figure 2.** One three-point stencil at times $n$ and $n+1$. Highlight the row or rows each method uses. FTCS reads known values. The other two solve for the new row.

---

## 04 · Deriving the FTCS update

Use forward time and centred space in $u_t=\kappa u_{xx}$.

$$
\frac{U_j^{n+1}-U_j^n}{\Delta t}
=\kappa\frac{U_{j-1}^n-2U_j^n+U_{j+1}^n}{h^2}.
$$

Hence

$$
\boxed{U_j^{n+1}=U_j^n+r(U_{j-1}^n-2U_j^n+U_{j+1}^n)},
\qquad r=\frac{\kappa\Delta t}{h^2}.
$$

The weights are $r,1-2r,r$. At $r=1/2$ the centre weight vanishes. What happens when it turns negative?

---

## 05 · Von Neumann analysis predicts a limit of one half

**Assumptions from Lecture 5**

1. Constant coefficients and a uniform grid.
2. Fourier modes on an infinite or periodic domain.

Insert $U_j^n=G^n e^{ij\xi}$ into FTCS. Dividing out the common factor gives

$$
G(\xi)=1+r(e^{-i\xi}-2+e^{i\xi})
      =1-4r\sin^2(\xi/2).
$$

Require $|G(\xi)|\le1$ for **every** $\xi\in[0,\pi]$. The minimum occurs at $\xi=\pi$, so $1-4r\ge-1$. Thus $0\le r\le1/2$.

> **Figure 3.** Plot signed $G$ for $r=0.49,0.51$. Highlight the small region below $-1$ near $\pi$. Keep assumption 2 visible when we revisit this plot.

---

## 06 · BTCS and CN stay bounded for every step size

Write $M=\operatorname{tridiag}(1,-2,1)$ on the interior nodes, so $\Delta t L_h=rM$.

**BTCS**

$$
(I-rM)U^{n+1}=U^n,\qquad
G_{\rm BE}(\xi)=\frac{1}{1+4r\sin^2(\xi/2)}.
$$

**Crank–Nicolson**

$$
(I-\tfrac12rM)U^{n+1}=(I+\tfrac12rM)U^n,\qquad
G_{\rm CN}(\xi)=\frac{1-2r\sin^2(\xi/2)}{1+2r\sin^2(\xi/2)}.
$$

Both satisfy $|G|\le1$ for all $r\ge0$. Only FTCS predicts a stability boundary between $0.49$ and $0.51$. Let us try to see it.

---

## 07 · The first test looks stable on both sides

Keep the original sine. Take 60 FTCS steps at $r=0.49$ and $0.51$. In our first test the norm falls in both runs. From those two curves alone, we might conclude that both steps are safe.

To investigate, use the worksheet grid of **100 intervals and 99 interior nodes** throughout the example.

If $0.51$ is too large, why does the computed rod still cool?

> **Figure 4.** Show just the two smooth profiles before and after 60 steps on the worksheet grid. Compare by step number since the final times differ. The worksheet-grid norm ratios after 60 steps are 0.97140 and 0.97025.
>
> **Speaking cue.** We are showing a deliberately inconclusive test first for the narrative. In the actual protocol, predict the dangerous mode and its growth before running the test.

---

## 08 · Did the fixed ends change the prediction?

Return to **assumption 2**. Our rod has two fixed ends. The infinite-grid calculation allowed $\xi=\pi$. Which modes actually fit the rod?

A sine $\sin(j\theta)$ already vanishes at $j=0$. The other end requires $\sin(N\theta)=0$. The independent modes are

$$
\theta_k=k\pi h,\qquad k=1,\ldots,N-1.
$$

There are $N-1$ interior degrees of freedom. Taking $k=N$ gives zero at every node. The most oscillatory admissible mode therefore has

$$
\theta_{\max}=\frac{(N-1)\pi}{N}<\pi.
$$

> **Figure 5.** Show a small grid with the lowest sine, the highest sine and the zero samples at $k=N$. Use dots at nodes. The Problem Pack counts interior nodes with $N$, giving $N\pi/(N+1)$ in that convention. Here we follow Lecture 5 and the worksheet.

---

## 09 · The boundary correction is too small to explain $0.51$

Each sine is a combination of opposite Fourier modes with the same $G$. The sines form an orthogonal basis. We can reuse the FTCS formula and check only the angles that fit.

$$
G(\theta_{\max})\ge-1
\quad\Longleftrightarrow\quad
r\le\frac{1}{2\sin^2(\theta_{\max}/2)}
=\frac{1}{2\cos^2(\pi/(2N))}.
$$

For the worksheet grid, $N=100$ intervals and 99 interior nodes give

$$
0.49<0.5<\underbrace{0.500123\ldots}_{\text{exact grid limit}}<0.51.
$$

So $0.51$ still exceeds the exact limit. The rod admits a growing mode. Did our initial condition contain it?

> **Figure 6.** Magnify the end of Figure 3. Mark $99\pi/100$ just to the left of $\pi$. Both fall below $G=-1$ at $r=0.51$.

---

## 10 · The initial sine selects just one mode

On the worksheet grid, $U_j^0=\sin(\pi x_j)=\sin(j\pi/100)$. This is exactly $k=1$. After $n$ FTCS steps in exact arithmetic,

$$
U_j^n=G(\theta_1)^n\sin(j\pi/100).
$$

At $r=0.51$,

$$
G(\theta_1)\approx0.999497,\qquad
G(\theta_{99})\approx-1.039497.
$$

The grid **allows** mode 99. The initial condition gives it **zero amplitude**. Roundoff can seed it later, but the short run mostly measures mode 1.

> **Figure 7.** Show the initial spectrum next to the predicted curves and measured amplification factors. Only the bar at $k=1$ is nonzero. Shade the growing modes $92$ through $99$.

---

## 11 · Change the initial data and predict the outcome

Keep $N=100$ and the same two ratios. First isolate $U_j^0=\sin(99\pi j/100)$. Then try a unit step up at $x=0.4$ and down after $x=0.6$. Its sharp edges excite several high modes.

**Prediction for the pure highest mode**

| $r$ | Signed factor per step | Norm ratio after 60 steps |
|---:|---:|---:|
| 0.49 | −0.95952 | 0.0838 |
| 0.51 | −1.03950 | 10.2185 |

Both runs alternate in sign. Only one grows. A measured high mode that shrinks at $0.51$ would contradict our prediction.

> **Figure 8.** Place the original sine, the highest admissible sine and the rectangular pulse side by side. Show the pulse’s nonzero mode-99 coefficient. Keep the pure-mode prediction separate from the whole pulse norm.

---

## 12 · The high mode exposes the failure

Look again at the smooth runs. This time add the highest sine on the same grid. At $r=0.51$ its oscillations grow while the original sine continues to decay.

The rectangular pulse makes the same effect visible in a temperature profile. Its sharp edges supply high modes. Below the limit they fade. Above it they grow into a visible zigzag.

> **Figure 9.** Show the measured mode histories with the predicted values as hollow circles. Show the pulse at step 60.
>
> **Measured high-mode norm ratios at step 60.** $0.08378$ at $r=0.49$ and $10.21849$ at $r=0.51$.

---

## 13 · Once the step is stable, how fast does the error fall?

Return to smooth data for the convergence test. Measure the error at a common final time in both norms,

$$
\|e\|_{2,h}=\left(h\sum_j|e_j|^2\right)^{1/2},
\qquad \|e\|_\infty=\max_j|e_j|.
$$

| Expected order in either norm | FTCS | BTCS | CN |
|---|---:|---:|---:|
| Space | 2 | 2 | 2 |
| Time | 1 | 1 | 2 |

In both norms the measured space and time orders are approximately $(2,1)$ for FTCS and BTCS and $(2,2)$ for CN.

> **Figure 10.** Two log–log panels, error against $h$ and against $\Delta t$. Use method colours and norm line styles. Label measured slopes. For space, check the time error against exact grid evolution. For time, use the forced quadratic test whose spatial differences are exact. Keep the pulse for the stress test.

---

## 14 · When does FTCS converge or become unstable?

**Refinement.** Fix $k$ and keep $r=0.25$. All modes are stable, and the final error falls as $O(h^2)$ along $\Delta t=0.25h^2/\kappa$.

**Instability test.** Fix $N=100$ and excite $k=99$. At $r=0.51$, $|G_{99}|\approx1.0395$ and the norm grows by a factor of $10.21849$ in 60 steps.

> **Figure 11.** Left, final error against $h$ at $r=0.25$ for fixed $k=1,4,8$. Right, the measured norm ratio of mode 99 at $r=0.49$ and $0.51$.

---

## 15 · Modal decay on the rod

Compare the magnitude of the highest sine coefficient for all three schemes at $N=100$.

> **Figure 12.** Show $r=0.49$ and $r=10$ side by side with the exact grid evolution. At $r=10$ BTCS damps the mode quickly and CN damps it slowly. The deliberately unstable FTCS run stops after two steps.

---

## 16 · Can a nonnegative temperature become negative?

Start with one at the centre node and zero elsewhere. Compare minimum and maximum temperature after one step.

> **Figure 13.** Compare all three schemes at $r=0.49,0.51,10$. At $0.51$ the FTCS minimum is $-0.02$. At $r=10$ CN also dips below zero. BTCS stays within $[0,1]$ at every tested ratio.

---

## 17 · Oscillation on the rod

Keep the sign of the highest sine coefficient. Exact diffusion preserves its sign.

> **Figure 14.** Compare the three signed histories at $r=0.51$ and $10$. FTCS grows and alternates. CN alternates while its magnitude decreases. BTCS retains a positive sign.

---

## 18 · What did the apparently stable run actually tell us?

The walls decide **which modes are possible**. The initial condition decides **which modes we see**.

At $r=0.51$, a falling sine and a growing high-frequency error are both predictions of the same FTCS formula.

For BTCS and CN the question changes. Once every mode stays bounded, we still need to check how quickly it decays and whether the temperature stays within bounds.

> **Transition.** If heat can now flow in two directions, which mode sets the explicit limit?

---

## 19 · A first look at heat on a square plate

On the unit square with zero temperature along all four edges,

$$
u_t=\kappa(u_{xx}+u_{yy}),\qquad
u_{\rm ex}=e^{-2\kappa\pi^2t}\sin(\pi x)\sin(\pi y).
$$

On an equally spaced grid the two directional contributions add,

$$
G(\xi,\eta)=1-4r\left[\sin^2(\xi/2)+\sin^2(\eta/2)\right].
$$

The minimum is $1-8r$. Requiring $1-8r\ge-1$ gives the mesh-independent FTCS limit **$r\le1/4$**.

> **Figure 15 · Saved plate model.** Show the initial field and the computed FTCS and CN fields at $T=0.05$ on one temperature scale. Mark the centre. CN uses a sparse direct solve and reuses its factorisation.

---

## 20 · The first plate tests recover the expected orders

| Saved plate results, $L^2_h$ slopes | Space | Time |
|---|---:|---:|
| FTCS | 2.000 | 1.001 |
| CN | 2.000 | 2.001 |

The plate tightens the FTCS step restriction. The measured orders remain close to those on the rod.

> **Figure 16 · Saved.** Show spatial refinement on the left and temporal refinement on the right. Overlay FTCS and CN in each panel and label the fitted slopes.

---

## 21 · What remains for the final report?

**Repeat the rod investigation on the plate.** Extend the comparison to all three schemes. Test the fastest product mode around $r=1/4$, check both error norms and inspect extrema and oscillations.

**What does a larger stable step buy us?** FTCS has a cheap update but needs smaller steps on finer grids. BTCS and CN pay for a solve each step. CN’s second-order time accuracy may save steps on smooth data, while oscillations may limit that advantage for sharp data.

We will compare total time at the same error tolerance. The lesson from $r=0.51$ carries over. A useful comparison has to include the modes that could make the method fail.
