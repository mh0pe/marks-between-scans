# Multi-Resolution Landmark & 3D Field Registration (`registration/`)

Pure-`numpy` / `scipy` volumetric registration, Fourier Ring / Shell Correlation (`FRC`), and independent cross-resolution landmark validation modules complementing the sheet-transfer CLI tools in [`../README.md`](../README.md).

## Modules

| Module | Purpose |
|---|---|
| [`__init__.py`](__init__.py) | Package entrypoint re-exporting submodules and primary registration, FRC, landmark, tube, and audit functions. |
| [`field_registration.py`](field_registration.py) | Coarse-to-fine 3D translation pyramid (`pyramid_register`) with `±2`-voxel local Chebyshev NCC search and sub-voxel DFT refinement, plus polar-domain axial rotation + 3D translation (`register_rotation_translation`). |
| [`frc.py`](frc.py) | 3D Fourier Ring / Shell Correlation (`frc_curve`, `FRCResult`, `hann_window`, `shell_index`) with `1/7`-threshold resolution estimation, single-volume noise splits (`alternating_split`, `checkerboard_split`), and sub-voxel FFT phase correlation (`phase_correlation_shift`, `apply_shift`). |
| [`landmarks.py`](landmarks.py) | Native-to-binned and binned-to-native coordinate maps (`to_binned`, `to_native`), axis-aligned stroke-termination detectors (`ends`, `choose`, `end_of`, `binned_profile`), and IRLS circular inner-edge support-tube fitting (`inner_edge`). |
| [`tubes.py`](tubes.py) | Cross-resolution support-tube inner-edge offset and scale comparison across paired native depth slabs and binned CT slices (`row`, `measure_slabs`, CLI `python -m registration.tubes`). |
| [`judge.py`](judge.py) | Two-stage cluster-bootstrapped registration residual evaluator and synthetic shift-sensitivity controls (`judge`, `interval`, `shifted`, `noticed`, CLI `python -m registration.judge`). |

## Quick Usage

### 3D Coarse-to-Fine Field Registration & FRC

```python
import numpy as np
from registration import apply_shift, frc_curve, pyramid_register, register_rotation_translation

rng = np.random.default_rng(0)
ref = rng.normal(size=(32, 32, 32))
true_shift = np.array([3.25, -2.5, 1.75])
mov = apply_shift(ref, -true_shift)

reg = pyramid_register(ref, mov, levels=2, upsample=20)
aligned = apply_shift(mov, reg["shift"])
frc = frc_curve(ref, aligned, voxel_size_um=8.0)
print(np.round(reg["shift"], 2), round(reg["peak"], 3), frc.crossing_shell)
```

For acquisitions re-mounted at a different angle around the cylinder axis (`rotation_axis=0` by default):

```python
result = register_rotation_translation(ref, mov, rotation_axis=0, levels=2, upsample=10)
print(result["rotation_deg"], result["shift"])
```

### Multi-Resolution Landmark & Support-Tube Audit

```python
import numpy as np
from registration import end_of, inner_edge, judge_residuals, to_binned, to_native

native_pt = np.array([2600.0, 1560.0, 1614.0])
binned_pt = to_binned(native_pt)
roundtrip_pt = to_native(binned_pt)
assert np.allclose(native_pt, roundtrip_pt, atol=1e-6)
```

## Offline Test & Coverage Verification

Synthetic unit tests live in [`../tests/test_registration.py`](../tests/test_registration.py):

```bash
python3 -m pytest --cov=registration --cov-report=term-missing --cov-fail-under=95 tests/test_registration.py
```
