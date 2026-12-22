# Hawking radiation of an interacting field at first order

[The paper](hawking-first-order.pdf) (27 pages) treats a massless scalar field with interaction λφ⁴/4! and a star that collapses to a black hole. By Noah Gibson, prepared with the help of an AI system. **The proofs have not been checked by an independent expert.** It concerns problem [G2](https://open-quantum-problems.vercel.app/p/G2) at first order in λ only. G2 itself, which asks for every order, is still open.

| Claim | Where | Status |
| --- | --- | --- |
| At order λ all n-point functions of the detected field, smeared in time and angle, converge at late times. All interaction points are included | Theorem 1 | Proof in the paper, from one published decay theorem (Tataru) and standard facts on heat kernels and Hadamard states |
| The limit is stationary and independent of the collapse and of renormalization choices | Theorem 1 | Same |
| Two-point function: the Hawking temperature is unchanged, only the grey-body factors change, by the potential (λ/2)F⟨φ²⟩ | Theorem 2 (i) | Same; formula tested numerically |
| The limit has a connected four-point function, so it is not Gaussian | Theorem 2 (ii) | Proof in the paper, including that it is not zero (Proposition 15); the low-frequency law behind this is tested numerically |
| The energy flux at a sharp time converges in each angular mode at orders 1 and λ, and the sum of the limits converges | Theorem 3 | Proof in the paper. The limit is taken mode by mode: at a finite time the sum over modes at order λ is expected to diverge logarithmically (remark in Section 8, a flat-space computation) |
| Before the collapse the state is the ground state of the interacting field at order λ | Appendix B | Proof in the paper |
| Late luminosity 7.438687(1)·10⁻⁵/M² × (1 − 1.364(2)·10⁻³ λ), emitted quanta 6.648539(1)·10⁻⁴/M × (1 − 2.014(6)·10⁻³ λ). The numbers in parentheses bound the error in the last digit | Theorem 4 | Computer-assisted proof (Appendix C and the folder `proof`). It assumes that NumPy and the processor work as specified. The free luminosity agrees with the published 7.44·10⁻⁵/M² |
| Order λ² and higher, massive fields, collapse without spherical symmetry, detectors at a finite radius | Section 10 | Not covered |

## Files

- `paper.typ`, `refs.yml`, `render.py`: the paper. The figures are drawn from the two data files.
- `modes.py`: waves of one frequency. `square.py`: the local square ⟨φ²⟩, writes `square.csv`. `size.py`: the change of the emission, writes `emission.csv`. `packets.py`: both first-order terms from their integrals over spacetime.
- `collapse.py`: the collapse of a null shell, evolved on a grid, for the last two rows of Table 2.
- `check.py`: twelve checks.
- `proof/`: the computer-assisted proof of Theorem 4. `bounds.py` puts the parts together and writes `intervals.csv`, the proven intervals. `balls.py` is the arithmetic with error bounds, `waves.py` the solver for the wave equation. `transmission.py`, `euclid.py`, `thermal.py` and `vacuum.py` compute the modes and the local square. `highmodes.py` and `tails.py` bound what is not computed. `test.py` tests the code and is not part of the proof. The folder `parts`, which `bounds.py` creates, holds intermediate results; delete it to compute everything again.

With Python 3.12:

```sh
python -m pip install -r requirements.txt
export OMP_NUM_THREADS=1
python square.py
python size.py
python proof/bounds.py
python proof/test.py
python check.py
python render.py
```

On ten cores `proof/bounds.py` takes about five minutes if `parts` is missing, and a few seconds otherwise. Every other step takes about a minute or less.
