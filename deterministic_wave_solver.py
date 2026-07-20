import numpy as np

# ----------------------------------------------------------------------
# Core numerical functions (keep the exact verified logic)
# ----------------------------------------------------------------------

def laplacian_periodic(field, dx, dy):
    """
    2D periodic Laplacian using second-order central differences.
    Uses np.roll for periodic boundary conditions.
    """
    return (
        (np.roll(field, -1, axis=0) - 2.0 * field + np.roll(field, 1, axis=0)) / dx**2
        +
        (np.roll(field, -1, axis=1) - 2.0 * field + np.roll(field, 1, axis=1)) / dy**2
    )


def cross_time_energy(current, next_field, dx, dy, dt, c):
    """
    Discrete energy invariant for the leapfrog scheme.
    Uses forward differences for gradients – this is deliberately chosen
    because it pairs exactly with the leapfrog update to yield conservation.
    """
    velocity = (next_field - current) / dt

    # Forward differences (consistent with the leapfrog derivation)
    grad_x_cur = (np.roll(current, -1, axis=0) - current) / dx
    grad_y_cur = (np.roll(current, -1, axis=1) - current) / dy
    grad_x_next = (np.roll(next_field, -1, axis=0) - next_field) / dx
    grad_y_next = (np.roll(next_field, -1, axis=1) - next_field) / dy

    return 0.5 * dx * dy * np.sum(
        velocity**2 + c**2 * (grad_x_cur * grad_x_next + grad_y_cur * grad_y_next)
    )


# ----------------------------------------------------------------------
# Main simulation
# ----------------------------------------------------------------------

def main():
    # ------------------------------
    # 1. Physical & grid parameters
    # ------------------------------
    N = 10                     # grid size (N x N)
    STEPS = 100                # number of time steps
    DX = 1.0                   # grid spacing in x
    DY = 1.0                   # grid spacing in y
    C = 1.0                    # wave speed
    DT = 0.2                   # time step

    # ------------------------------
    # 2. Stability check (CFL)
    # ------------------------------
    cfl = (C * DT / DX) ** 2 + (C * DT / DY) ** 2
    assert cfl <= 1.0, f"CFL condition violated: {cfl:.4f} > 1"
    print(f"CFL number: {cfl:.4f} (stable)\n")

    # ------------------------------
    # 3. Initial conditions
    # ------------------------------
    # Central displacement impulse
    u = np.zeros((N, N), dtype=np.float64)
    u[N // 2, N // 2] = 1.0
    initial_sum = float(np.sum(u))

    # Second-order start for zero initial velocity:
    # u^{-1} = u^0 + 0.5*dt^2*c^2 * Laplacian(u^0)
    u_previous = u + 0.5 * (C * DT) ** 2 * laplacian_periodic(u, DX, DY)

    # ------------------------------
    # 4. Time-stepping loop
    # ------------------------------
    reference_energy = None
    max_sum_drift = 0.0
    max_energy_drift = 0.0

    print(f"{'Step':>4} | {'Sum':>18} | {'Energy':>18} | {'Sum Drift':>12} | {'Energy Drift':>12}")
    print("-" * 75)

    for step in range(1, STEPS + 1):
        # Leapfrog update
        lap = laplacian_periodic(u, DX, DY)
        u_next = 2.0 * u - u_previous + (C * DT) ** 2 * lap

        # Diagnostics
        field_sum = float(np.sum(u_next))
        energy = cross_time_energy(u, u_next, DX, DY, DT, C)

        if reference_energy is None:
            reference_energy = energy

        sum_drift = abs(field_sum - initial_sum)
        energy_drift = abs(energy - reference_energy)

        max_sum_drift = max(max_sum_drift, sum_drift)
        max_energy_drift = max(max_energy_drift, energy_drift)

        # Tight tolerances – easily satisfied with float64 for 100 steps
        assert sum_drift < 1e-12, f"Sum drift too high at step {step}: {sum_drift:.3e}"
        assert energy_drift < 1e-12, f"Energy drift too high at step {step}: {energy_drift:.3e}"

        # Print every 10 steps (and the final one)
        if step % 10 == 0 or step == STEPS:
            print(f"{step:4d} | {field_sum:18.12f} | {energy:18.12f} | {sum_drift:12.3e} | {energy_drift:12.3e}")

        # Shift for next iteration
        u_previous, u = u, u_next

    # ------------------------------
    # 5. Final summary
    # ------------------------------
    print("-" * 75)
    print(f"Maximum field-sum drift: {max_sum_drift:.3e}")
    print(f"Maximum energy drift:     {max_energy_drift:.3e}")
    print("\nFinal displacement grid (after {} steps):".format(STEPS))
    print(u)

    # ------------------------------
    # 6. Optional visualisation
    # ------------------------------
    try:
        import matplotlib.pyplot as plt
        plt.figure(figsize=(6, 5))
        plt.imshow(u, origin='lower', cmap='viridis', interpolation='nearest')
        plt.colorbar(label='Displacement')
        plt.title(f'2D Wave – final state (N={N}, steps={STEPS})')
        plt.xlabel('X index')
        plt.ylabel('Y index')
        plt.tight_layout()
        plt.show()
    except ImportError:
        print("\n(Matplotlib not installed – skipping plot)")


if __name__ == "__main__":
    main()
