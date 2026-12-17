# Adaptive Kuramoto Model (Seliger, Young & Tsimring 2002)

MATLAB implementation of the adaptive Kuramoto model from
[Phys. Rev. E 65, 041906 (2002)](https://doi.org/10.1103/PhysRevE.65.041906).

## Model

N coupled phase oscillators with slowly adapting Hebbian couplings:

    dφ_i/dt  = ω_i − (1/N) Σ_j K_ij sin(φ_i − φ_j)
    dK_ij/dt = ε (α cos(φ_i − φ_j) − K_ij)

- `ω_i` — natural frequency of oscillator i (uniform in [0, ΔΩ])
- `K_ij` — adaptive coupling matrix (symmetric, zero diagonal)
- `α` — adaptation amplitude (Hebbian target)
- `ε` — slow adaptation rate (time-scale separation parameter)

## Effect of the adaptation rate ε

The same model with N = 8, α = 1, ΔΩ = 1, and two values of ε:

**ε = 0.01 (slow adaptation):** the coupling evolves ~100× slower than
the phases. K responds to the time-averaged cos(φ_i − φ_j), so for
drifting pairs the driving term averages to zero and the coupling
fades. The system is in the "memory" regime — only persistent
correlations grow.

![ε = 0.01](media/kuramoto_eps_0.01.gif)

**ε = 1 (fast adaptation):** no time-scale separation. K chases the
instantaneous cos(φ_i − φ_j), so the coupling flickers at the phase
difference frequency. No persistent structure forms.

![ε = 1](media/kuramoto_eps_1.gif)

## Files

| File | Purpose |
|---|---|
| `kuramoto_rhs.m` | ODE right-hand side |
| `simulate_kuramoto.m` | Integration wrapper (ode15s, adaptive sampling) |
| `animate_kuramoto.m` | Two-figure animation with GIF export |
| `kuramoto_example.m` | Driver: build model, simulate, animate |

## Running

```matlab
kuramoto_example