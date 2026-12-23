import numpy as np
from climt._core.snow_ice_column import solve_column, Dirichlet, Flux


def test_dirichlet_both_ends_reaches_linear_steady_state():
    n = 21
    kappa = np.full(n - 1, 2.0)
    rho = np.full(n - 1, 900.0)
    c = np.full(n - 1, 2000.0)
    T = np.full(n, 260.0)
    dz = 0.1
    dt = 50.0
    # Bottom held at 270 K, top at 250 K -> steady state is linear in z.
    T_new = T.copy()
    for _ in range(20000):
        T_new = solve_column(rho, c, kappa, T_new, dt, dz,
                             top_bc=Dirichlet(250.0), bottom_bc=Dirichlet(270.0))
    expected = np.linspace(270.0, 250.0, n)  # index 0 = bottom
    assert np.allclose(T_new, expected, atol=0.05)


def test_flux_top_bc_matches_gradient():
    n = 11
    kappa = np.full(n - 1, 2.0)
    rho = np.full(n - 1, 900.0)
    c = np.full(n - 1, 2000.0)
    T = np.linspace(270.0, 260.0, n)
    dz = 0.1
    dt = 10.0
    # A prescribed downward flux at the top should warm the top node.
    T_new = solve_column(rho, c, kappa, T.copy(), dt, dz,
                         top_bc=Flux(30.0), bottom_bc=Dirichlet(270.0))
    assert T_new[-1] > T[-1]
    assert not np.any(np.isnan(T_new))


def test_solver_no_nan_and_bounded_for_random_profiles():
    rng = np.random.default_rng(0)
    for _ in range(50):
        n = rng.integers(5, 40)
        kappa = rng.uniform(0.3, 2.3, n - 1)
        rho = rng.uniform(300.0, 950.0, n - 1)
        c = rng.uniform(1500.0, 2200.0, n - 1)
        T = rng.uniform(250.0, 272.0, n)
        out = solve_column(rho, c, kappa, T, 30.0, 0.1,
                          top_bc=Flux(rng.uniform(-50, 50)),
                          bottom_bc=Dirichlet(271.0))
        assert not np.any(np.isnan(out))
        # implicit diffusion cannot create a new extremum beyond BCs + init
        assert out.min() > 240.0 and out.max() < 290.0


# --- linearised surface flux (implicit skin) ---------------------------------------------


def _ice_column(n=200, depth=10.0):
    rho = np.full(n - 1, 917.0)
    c = np.full(n - 1, 2106.0)
    kappa = np.full(n - 1, 2.2)
    temperature = np.linspace(250.0, 255.0, n)     # node 0 bottom, node n-1 top
    return rho, c, kappa, temperature, depth / n


def test_flux_with_zero_coefficient_is_the_plain_flux_bit_for_bit():
    rho, c, kappa, t, dz = _ice_column()
    plain = solve_column(rho, c, kappa, t, 600.0, dz, Flux(-40.0), Dirichlet(250.0))
    zero = solve_column(rho, c, kappa, t, 600.0, dz, Flux(-40.0, coefficient=0.0),
                        Dirichlet(250.0))
    np.testing.assert_array_equal(plain, zero)


def test_linearised_flux_is_the_plain_flux_it_ends_at():
    """With flux F0 - beta (T_top_new - T0), the column equals the plain-flux solve with the
    flux evaluated at the new top temperature: the boundary is implicit, nothing is lost."""
    rho, c, kappa, t, dz = _ice_column()
    f0, beta, t0 = -40.0, 60.0, t[-1]
    implicit = solve_column(rho, c, kappa, t, 600.0, dz,
                            Flux(f0 + beta * t0, coefficient=beta), Dirichlet(250.0))
    applied = f0 - beta * (implicit[-1] - t0)
    plain = solve_column(rho, c, kappa, t, 600.0, dz, Flux(applied), Dirichlet(250.0))
    np.testing.assert_allclose(implicit, plain, rtol=0, atol=1e-9)


def test_linearised_flux_is_stable_where_the_explicit_flux_is_not():
    """(dF/dT) dz / k = 60 * 0.05 / 2.2 ~ 1.4 > 1: explicit skin oscillates and grows."""
    rho, c, kappa, t, dz = _ice_column()
    air, beta = 265.0, 60.0
    explicit, implicit = t.copy(), t.copy()
    tops_e, tops_i = [], []
    for _ in range(40):
        explicit = solve_column(rho, c, kappa, explicit, 600.0, dz,
                                Flux(-beta * (explicit[-1] - air)), Dirichlet(250.0))
        implicit = solve_column(rho, c, kappa, implicit, 600.0, dz,
                                Flux(beta * air, coefficient=beta), Dirichlet(250.0))
        tops_e.append(explicit[-1])
        tops_i.append(implicit[-1])
    assert np.max(np.abs(np.diff(tops_e))) > 100.0
    assert np.all(np.diff(tops_i) > -1e-12) and tops_i[-1] < air
