"""Small OpenMP scaling benchmark for Fixi."""

import time

import numpy as np
import pyfixi

N_PAIRS = 1000000
N_REPEATS = 5
THREAD_COUNTS = [1, 2, 3, 4, 5, 6]


def main():
    n_atoms = 2 * N_PAIRS
    reference = np.zeros((n_atoms, 3))
    reference[1::2, 0] = 1.0
    proposed = reference.copy()
    proposed[1::2, 0] = 1.02
    masses = np.ones(n_atoms)

    pairs = []
    for i in range(N_PAIRS):
        pair = pyfixi.FixedBondLengthPair()
        pair.i = 2 * i
        pair.j = 2 * i + 1
        pair.dij = 1.0
        pairs.append(pair)

    rattle = pyfixi.Rattle(500, 1e-13, pairs)
    cell = np.array([10.0, 10.0, 10.0])
    pbc = [False, False, False]

    single_thread_time = None
    print(f"{N_PAIRS:,} independent bond constraints")
    print("threads    time [ms]    speedup")

    for n_threads in THREAD_COUNTS:
        pyfixi.set_num_threads(n_threads)

        # Warm up before timing.
        adjusted = proposed.copy()
        rattle.adjust_positions(reference, adjusted, masses, cell, pbc)

        elapsed = 0.0
        for _ in range(N_REPEATS):
            adjusted[:] = proposed
            start = time.perf_counter()
            rattle.adjust_positions(reference, adjusted, masses, cell, pbc)
            elapsed += time.perf_counter() - start

        average = elapsed / N_REPEATS
        if single_thread_time is None:
            single_thread_time = average
        print(
            f"{n_threads:7d}    {1000 * average:9.3f}    "
            f"{single_thread_time / average:7.2f}x"
        )


if __name__ == "__main__":
    main()
