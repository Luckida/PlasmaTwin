"""Illustrative isolated benchmark; not a whole-solver benchmark."""
import timeit
import numpy as np


def main():
    phases = np.random.default_rng(42).random((48, 32, 32, 8))
    old = lambda: [phases.sum(axis=(2, 3))[z] for z in range(len(phases))]
    new = lambda: [phases[z].sum(axis=(1, 2)) for z in range(len(phases))]
    np.testing.assert_array_equal(old(), new())
    t_old = min(timeit.repeat(old, repeat=5, number=4)) / 4
    t_new = min(timeit.repeat(new, repeat=5, number=4)) / 4
    print(f'Old {t_old:.6f} s; local {t_new:.6f} s; speed-up {t_old/t_new:.1f}x')
    print('Only local population extraction is benchmarked, NOT the whole solver.')


if __name__ == '__main__':
    main()
