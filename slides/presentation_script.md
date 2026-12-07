# Presentation script

**Why is FTCS still “stable” at $r=0.51$?**  
21 slides. Aim for roughly ten minutes. Give the most time to slides 7–12.

## 01 · Why is FTCS still “stable” at $r=0.51$?

“Forward Euler gives us a step-size limit for heat diffusion. We ran just past it and the rod still looked fine. We'll use that result to see what a stability test has to measure.”

## 02 · Start with a rod that cools in a known way

“We hold both ends at zero and start with one sine wave. The exact solution keeps that shape and loses amplitude. This gives us something to check and, as we'll see, it also makes the first test unusually forgiving.”

## 03 · Three methods differ in when they measure curvature

“The stencil compares a point with its neighbours. FTCS takes this difference from the old row. BTCS takes it from the new row. Crank–Nicolson averages the two, so both implicit methods solve for the new row.”

## 04 · Deriving the FTCS update

“Take a forward difference in time and the three-point centred difference in space. Multiplying by the time step gives the FTCS update. The dimensionless ratio $r$ includes $h^2$ because we're taking a second derivative.”

## 05 · Von Neumann analysis predicts a limit of one half

“Here are the two assumptions. We keep $\kappa$ and the spacing constant and use Fourier modes on an infinite or periodic domain. Substitution gives the one-step multiplier. The shortest wave has angle $\pi$, where requiring the multiplier to stay above minus one gives the half limit.”

## 06 · BTCS and CN stay bounded for every step size

“The same spatial matrix appears in both solves. These two multipliers stay within magnitude one for every positive step size. So the boundary crossing we want to see belongs to FTCS.”

## 07 · The sine test still looks convergent at $r=0.51$

“The profiles on the left still look smooth after 60 steps. The two error plots compare all three methods at $r=0.51$. There are five time steps, each paired with a finer grid to keep $r$ fixed. We compare at the same final time against a time-accurate reference on each grid. The $L^2_h$ error measures the error across the rod, and the $L^\infty$ error shows the largest nodal error. Why do the FTCS errors still fall?”

## 08 · Did the fixed ends change the prediction?

“Let's revisit assumption two. The rod has fixed ends. A sine has to vanish at both. In the lecture notation there are $N$ intervals and $N-1$ interior nodes. The highest independent angle is $(N-1)\pi/N$.”

## 09 · The boundary correction is too small to explain $0.51$

“The sines form a basis, so we use the same multiplier evaluated on those angles. At $N=100$, the correction raises the limit to about $0.5001$. That still leaves $0.51$ above it. We need to look at what we put into the grid.”

## 10 · The initial sine selects just one mode

“The initial sine is exactly mode one. Its factor is about $0.9995$, so it decays. Mode 99 has a factor below minus one, but its initial coefficient is zero in exact arithmetic. A short smooth run barely probes the high modes.”

## 11 · Change the initial data and predict the outcome

“We now give the fastest mode a nonzero amplitude. It should alternate in both runs. At $0.49$ its magnitude should shrink to about eight percent after 60 steps. At $0.51$ it should grow about tenfold. A rectangular pulse gives us a temperature profile with high modes already in it.”

## 12 · The high mode exposes the failure

“The measured curves follow the predicted circles. Follow the high mode at $0.51$, then look at the zigzag around the pulse. We changed the initial data and kept the grid and ratio fixed within each comparison.”

## 13 · The step changes the time-refinement result

“We repeat both error plots with the step. We use the same grid sequence, time steps and final time. Read from right to left as we refine. FTCS makes more steps at the same unstable ratio, and the step supplies high modes for those updates to amplify. Both FTCS errors rise. Both implicit methods' errors fall.”

## 14 · FTCS instability with the step initial condition

“We follow mode 99 inside the step on one set of axes. At $r=0.49$ it decays and at $r=0.51$ it grows. The $r=10$ trace is the short line on the left. It grows about fifteen hundred times in two steps, where we stop the run.”

## 15 · Modal decay on the rod

“Now we initialise each method with only mode 99 and compare magnitudes. FTCS decays at $0.49$ and grows at $0.51$. At $r=10$ FTCS grows very rapidly. BTCS quickly removes the mode, while CN leaves much more of it after the same number of steps.”

## 16 · Can a nonnegative temperature become negative?

“Here the starting data are one at the centre and zero elsewhere. A minimum below zero is unphysical. FTCS first crosses this bound at $0.51$ in our tests. At $r=10$ CN goes below zero as well, while BTCS stays within the starting range.”

## 17 · Oscillation on the rod

“Now keep the sign of the mode coefficient. Both FTCS and CN can flip signs. Look at the envelopes. The unstable FTCS example grows while the large-step CN example alternates with shrinking magnitude. BTCS keeps the sign.”

## 18 · What did the smooth test actually tell us?

“The walls determine the possible modes and the initial profile determines which ones are present. The smooth test followed a decaying mode. The high-mode test made the instability visible. Damping and bounds need their own tests.”

## 19 · A first look at heat on a square plate

“The plate adds a second difference in the other direction. The most oscillatory pair doubles the largest contribution to the Fourier multiplier, so the uniform FTCS limit drops to one quarter. The panels show the initial plate and two numerical solutions. For CN we reuse a sparse factorisation.”

## 20 · The first plate tests recover the expected orders

“These are the plate convergence tests for FTCS and CN. The space slopes are near two. The time slopes are near one and two, respectively. The final report will include the full three-method comparison.”

## 21 · What remains for the final report?

“We'll present the plate stress tests and compare total measured time at the same error target. FTCS has inexpensive steps. BTCS and CN pay for solves, and CN's second-order accuracy may let it use fewer steps. The experiment will show when that advantage pays off.”
