# PAW+U fixes to the magnetic constraint (penalty) — patch of 2026-12-11

Applies to ABINIT 10.8.3 runs with `magconon /= 0`. Each change is tagged in the
source with its name (`coeffzero`, `tolfix`, `pawforcefix`).

## 1. coeffzero: zero the constraint coefficients

- **File/routine:** `src/55_abiutil/m_dens.F90`, `mag_penalty`.
- **Problem:** `coeffs_constr_dft` is allocated without being zeroed. Atoms with
  `spinat 0 0 0` (S, Br) are skipped in the loop, so their coefficients keep random
  memory. That random constraining potential is then added around those atoms.
- **Fix:** `coeffs_constr_dft = zero` right after `ABI_MALLOC(coeffs_constr_dft,…)` /
  `ABI_MALLOC(intgden,…)`.
- **Effect without it:** the SCF blows up (CESGA: nres2 → 150, +0.9 Ha), even when
  restarting from a converged state. This is the critical one.

## 2. tolfix: don't switch the constraint off for small coefficients

- **File/routine:** `m_dens.F90`, `add_atomic_fcts`.
- **Problem:** an atom is skipped when `sum(coeff²) < 1e-12`, i.e. when the penalty
  coefficient 2λ|m⊥| is below about 1e-6. Near the target direction (small canting)
  the constraint then silently disappears.
- **Fix:** skip only atoms whose coefficients are exactly zero:
  `if (all(coeffs_constr_dft(:,iatom)==zero)) cycle`.
- **Effect without it:** wrong or noisy constraining fields at small canting, the
  regime our Hessian, Usp and UsE runs work in.

## 3. pawforcefix: put the constraining potential into the PAW forces

- **Files:**
  - `m_dens.F90`: a new saved module array `v_constr_save`, filled in `mag_penalty`;
  - `src/67_common/m_forstr.F90` and `src/94_scfcv/m_scfcv_core.F90`: add
    `v_constr_save` to `vlocal` before the two `pawgrnl` calls when `magconon /= 0`.
- **Problem:** in PAW, the force term from the compensation charge (nhat/Dij) uses a
  local potential without the constraining potential, while the Hamiltonian
  includes it. Forces are then inconsistent with the constrained energy in canted
  states.
- **Effect without it:** wrong forces in canted or constrained runs, so the force
  route of Usp and anything else that uses forces under the penalty would be off.
  The field-route Usp and the Hessian don't use forces and are unaffected.

## Also in this patch

- `m_dens.F90`, `prtdenmagsph`: the integrated magnetic moments are printed with more
  digits (`f24.12` instead of `f16.6` / `f12.6`).

## Unaffected

`magconon 0` runs and DFPT runs (no penalty) don't touch any of this.
