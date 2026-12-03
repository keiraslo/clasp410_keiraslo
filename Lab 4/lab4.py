# CLaSP 410 - Lab 4 Code 
# Keira Slocum

## Boundary conditions to consider
# Edge - no heat flux at poles
# - q = -D partial T/ partial y = 0 at upper boundary

#Import libraries
from errno import EROFS #fix for read-only error for the GitHub view of the plots
import numpy as np
import matplotlib.pyplot as plt
# Run python3 lab4.py from the Lab 4 folder to generate the five plots

#Task 1
#equation 4: f(T, Axz)_j = λ∆t (B @ T_j) * (B @ Axz) / Axz
# begin w/ equation 2:  T_bar_j+1 = L^-1 T_bar_j
#  -> w/ L = I - λ∆tK where K is the tridiagonal matrix
# use table 1 values
# S0 = 1370, C_seawater = 4.2 x 10^6, rho_seawater=1020,
#       Gamma (thermal diffusivity) = 100 m^2/s, dz (mixed layer ocean depth) = 50m
#       emissivity = 1.0, albedo = water/ground:0.3 and ice/snow: 0.6
# for task one use albedo of 0.3

# Code equations 2 through 5 using table 1 values

# Defining inputs (Table 1 / lecture setup)
S0 = 1370.0  # W/m^2
earth_radius = 6378e3  # m
dz = 50.0  # mixed-layer depth, m
rho_seawater = 1020.0  # kg/m^3
C_seawater = 4.2e6
sigma = 5.67e-8  # W/m^2/K^4
kelvin_offset = 273.15
# Keep rho*C*dz as written in equation 5 and Table 1 labels C as volumetric
# Bigger mixed layer means it takes more energy to change the temperature
heat_capacity = rho_seawater * C_seawater * dz
diffusivity = 100.0  # m^2/s
emissivity = 1.0
albedo_gnd = 0.3
albedo_ice = 0.6
freeze_temp = -10.0  # deg C
dt = 365 * 24 * 60 * 60  # one year in seconds
task1_years = 10000
max_years = 300000  # for the equilibrium runs
steady_tol = 1e-7  # max change in deg C in one year

# Lecture grid: 0 = south pole, 180 = north pole
npoints = 18
dlat = 180 / npoints
lats = np.linspace(dlat / 2, 180 - dlat / 2, npoints)
plot_lats = lats - 90  # display standard latitude on the plots
dy = earth_radius * np.deg2rad(dlat)
# Bands get skinnier toward the poles so their cross sections get smaller
area = np.pi * dz * (2 * earth_radius + dz) * np.sin(np.deg2rad(lats))
weights = np.sin(np.deg2rad(lats))  # relative surface area of each latitude band


# Copied the course helpers here so everything runs from one file
def temp_warm(lats_in):
    """Return the fitted warm-Earth temperatures (C) at the given grid angles."""
    # These are the 18 warm Earth values from the helper we got with the lab
    warm_data = [-47, -19, -11, 1, 9, 14, 19, 23, 25,
                 25, 23, 19, 14, 9, 1, -11, -19, -47]
    spacing = 180 / len(warm_data)
    data_lats = np.linspace(spacing / 2, 180 - spacing / 2, len(warm_data))
    coeffs = np.polyfit(data_lats, warm_data, 2)
    return np.polyval(coeffs, lats_in)


def insolation(solar_constant, lat_grid):
    """Return the course helper's annual solar forcing in W/m^2 at each band."""
    # Average over longitude first and then work through the days of the year
    dlong = 0.01
    angle = np.cos(np.deg2rad(np.arange(0, 360, dlong)))
    angle[angle < 0] = 0
    solar_avg = solar_constant * angle.sum() / (360 / dlong)
    tilt = 23.5 * np.cos(2 * np.pi * np.arange(365) / 365)

    sunlight = np.zeros(lat_grid.size)
    # Do the same solar average for each band on the grid
    for i, lat in enumerate(lat_grid):
        zenith = lat - 90 + tilt
        zenith[zenith > 90] = 90
        sunlight[i] = solar_avg * np.cos(np.deg2rad(zenith)).sum() / 365
    return solar_avg * sunlight / 365


def latitude_diffusion_matrix(n, dy):
    """Build the second-derivative matrix with no-flux boundary conditions."""
    scale = 1.0 / dy**2
    matrix = np.zeros((n, n), dtype=float)

    # Only the inside rows have two neighbors on the grid
    for i in range(1, n - 1):
        matrix[i, i - 1] = scale
        matrix[i, i] = -2.0 * scale
        matrix[i, i + 1] = scale

    # Reflect the ghost points at the poles as shown in the lecture
    if n > 1:
        matrix[0, 0] = -2.0 * scale
        matrix[0, 1] = 2.0 * scale
        matrix[-1, -2] = 2.0 * scale
        matrix[-1, -1] = -2.0 * scale

    return matrix


def first_derivative_matrix(n, spacing):
    """Build B for the centered first derivative, including 1/(2*dy)."""
    B = np.zeros((n, n))
    for i in range(1, n - 1):
        B[i, i - 1] = -1
        B[i, i + 1] = 1
    # Leave first and last rows at zero for zero temperature gradient
    return B / (2 * spacing)


# Use the same latitude diffusion matrix here and in the spherical solver
def diffusion_matrix(n, dy):
    """Build the tridiagonal diffusion matrix K for a 1D no-flux system."""
    return latitude_diffusion_matrix(n, dy)


def equation_2_step(T, L_inv):
    """Advance the temperature vector using equation 2: T_{j+1} = L^{-1} T_j."""
    return L_inv @ T


# then, add in the spherical correction term (eq 3)
# eq 3: T_next = L^-1 [T_j + f(T, Axz)_j]
def equation_4_step(T, B, sphere_factor):
    """Find the spherical temperature correction from old T (in C).

    B is the centered derivative matrix. sphere_factor already contains
    lambda, dt and the gradient of the band area divided by the band area.
    """
    return sphere_factor * (B @ T)


def spherical_diffusion_step(T, latitudes, diffusivity, dt, dy, earth_radius):
    """Apply one implicit diffusion step with the spherical correction term."""
    n = len(T)
    second_derivative = latitude_diffusion_matrix(n, dy)
    operator = np.eye(n) - diffusivity * dt * second_derivative

    # latitudes here are standard degrees (-90 to 90)
    latitudes_rad = np.deg2rad(latitudes)
    band_area = np.pi * dz * (2 * earth_radius + dz) * np.cos(latitudes_rad)
    first_derivative = first_derivative_matrix(n, dy)
    sphere_factor = diffusivity * dt * (first_derivative @ band_area) / band_area
    correction = equation_4_step(T, first_derivative, sphere_factor)

    return np.linalg.solve(operator, T + correction)


K = diffusion_matrix(npoints, dy)
B = first_derivative_matrix(npoints, dy)
sunlight = insolation(S0, lats)
warm = temp_warm(lats)


def snowball_earth(initial_temp, diffusion, emiss, spherical=True,
                   radiation=True, dynamic_albedo=False, gamma=1.0,
                   flash_freeze=False, years=max_years, stop_at_steady=True,
                   step_seconds=dt):
    """Advance an initial band profile (C) and return the final profile (C).

    diffusion is in m^2/s, emiss is the longwave emissivity, and gamma
    multiplies the incoming sunlight. The flags switch the equation terms
    and ice feedback on and off. flash_freeze applies ice albedo on step 1.
    years is the maximum run length and step_seconds is the time step in s.
    """
    temp = np.array(initial_temp, dtype=float, copy=True)
    nsteps = round(years * dt / step_seconds)
    L = np.eye(npoints) - diffusion * step_seconds * K
    # Same matrix for every year
    # Build this once outside the time loop so each step just uses a matrix multiply
    L_inv = np.linalg.solve(L, np.eye(npoints))
    # Area stays the same through the run so do this part ahead of time
    sphere_factor = diffusion * step_seconds * (B @ area) / area
    incoming = gamma * sunlight
    albedo = np.full(npoints, albedo_gnd)

    # Keep the latest profile since we only need the final temperatures
    for j in range(nsteps):
        rhs = temp.copy()  # equation 2 just has the old temperature on the right
        if spherical:
            rhs += equation_4_step(temp, B, sphere_factor)  # equation 4, goes into equation 3

        if radiation:
            if dynamic_albedo:
                # Ice reflects more sunlight so the cold bands warm up less
                loc_ice = temp <= freeze_temp
                albedo[loc_ice] = albedo_ice
                albedo[~loc_ice] = albedo_gnd
            if flash_freeze and j == 0:
                # Start with everything iced over for this one step
                albedo[:] = albedo_ice
            # Convert to kelvin for outgoing radiation and keep the rest in Celsius
            outgoing = emiss * sigma * (temp + kelvin_offset)**4
            rhs += step_seconds / heat_capacity * (incoming * (1 - albedo) - outgoing)

        # Put the corrected right hand side through the diffusion step
        new_temp = equation_2_step(rhs, L_inv)
        if stop_at_steady and np.max(np.abs(new_temp - temp)) < steady_tol * step_seconds / dt:
            # Let a change of ice state take effect before calling it steady
            if not dynamic_albedo or np.array_equal(albedo == albedo_ice,
                                                    new_temp <= freeze_temp):
                return new_temp
        temp = new_temp

    if stop_at_steady:
        raise RuntimeError(f'No equilibrium after {years} years: diffusivity={diffusion}, emissivity={emiss}, gamma={gamma}.')
    return temp


def global_mean(temp):
    """Return the surface-area-weighted mean of a band temperature profile."""
    return np.average(temp, weights=weights)

#fix the read only error for the GitHub view of the plots
def save_plot(fig, filename):
    """Save a PNG when the current folder allows it."""
    try:
        fig.savefig(filename, dpi=160)
    except OSError as error:
        if error.errno != EROFS:
            raise
        # The GitHub view can show the plots even when it can't write PNGs
        print(f'Skipping {filename} because this folder is read-only')

def finish_figure(fig, ax, filename, xlabel, ylabel, title):
    """Label and save a task figure in the current folder."""
    ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    save_plot(fig, filename)


# VALIDATION (like the equilibrium and convergence checks in Lab 2)
def validate_model(basic, sphere, radiative):
    """Check the Task 1 profiles, the boundary equations and solver accuracy."""
    print('\nTEST 1: No-flux boundaries and constant temperature')
    flat = np.full(npoints, 10.0)
    np.testing.assert_allclose(K @ flat, 0, atol=1e-20)
    np.testing.assert_allclose(B @ flat, 0, atol=1e-14)
    np.testing.assert_allclose(
        snowball_earth(flat, diffusivity, emissivity, radiation=False), flat)
    # Like Lab 3, substitute the computed answer back into the matrix equation
    L = np.eye(npoints) - diffusivity * dt * K
    one_step = spherical_diffusion_step(warm, plot_lats, diffusivity, dt, dy, earth_radius)
    correction = diffusivity * dt * (B @ area) * (B @ warm) / area
    np.testing.assert_allclose(L @ one_step, warm + correction, rtol=0, atol=1e-10)
    np.testing.assert_allclose(one_step, snowball_earth(
        warm, diffusivity, emissivity, radiation=False, years=1, stop_at_steady=False))
    print('  Constant temperature stays fixed and the one-step equation balances.')

    # Radiation is in kelvin so below zero C is fine but below zero K is broken
    print('\nTEST 2: Finite temperatures and a known equilibrium')
    for name, profile in [('Basic diffusion', basic), ('Spherical', sphere),
                          ('Radiative', radiative)]:
        assert np.all(np.isfinite(profile)), name
        assert np.all(profile + kelvin_offset > 0), name
        print(f'  {name}: finite temperatures above absolute zero')
    # With no diffusion, absorbed shortwave balances emitted longwave in each band
    absorbed = sunlight * (1 - albedo_gnd)
    balance = (absorbed / (emissivity * sigma))**0.25 - kelvin_offset
    np.testing.assert_allclose(snowball_earth(warm, 0, emissivity), balance,
                               rtol=0, atol=0.002)
    np.testing.assert_allclose(
        snowball_earth(balance, 0, emissivity, years=1, stop_at_steady=False),
        balance, rtol=0, atol=1e-10)
    print('  The no-diffusion solution reaches and holds the blackbody equilibrium.')

    print('\nTEST 3: Timestep convergence against an exact solution')
    # This cosine mode is an eigenvector of the lecture's no-flux stencil
    # Its amplitude decays exponentially in the time-continuous grid equations
    angle = np.pi / (npoints - 1)
    mode = 20 * np.cos(angle * np.arange(npoints))
    decay_rate = 4 * diffusivity * np.sin(angle / 2)**2 / dy**2
    exact = mode * np.exp(-decay_rate * task1_years * dt)
    # Compare all three time steps to the same exact answer at the same year
    errors = []
    for step in [dt, dt / 2, dt / 4]:
        calculated = snowball_earth(mode, diffusivity, emissivity, spherical=False,
                                    radiation=False, years=task1_years,
                                    stop_at_steady=False, step_seconds=step)
        error = np.max(np.abs(calculated - exact))
        errors.append(error)
        print(f'  dt = {step / dt:g} yr, maximum error = {error:.6f} C')
    assert errors[2] < errors[1] < errors[0] < 0.1
    print('All validation checks passed.')


def task_1_solution():
    """Solve the lab's Task 1 setup using the constants listed in the notes."""
    print('---------Task 1---------')
    # Run each line in Figure 1 from the same warm initial conditions
    settings = dict(years=task1_years, stop_at_steady=False)
    basic = snowball_earth(warm, diffusivity, emissivity, spherical=False,
                           radiation=False, **settings)
    sphere = snowball_earth(warm, diffusivity, emissivity, radiation=False, **settings)
    radiative = snowball_earth(warm, diffusivity, emissivity, **settings)

    validate_model(basic, sphere, radiative)
    for label, profile in [('Basic diffusion', basic), ('Spherical', sphere),
                           ('Radiative', radiative)]:
        print(f'{label}: {profile.min():.2f} to {profile.max():.2f} C')

    plot_latitude_temperature(plot_lats, warm, basic, sphere, radiative)
    return radiative


# Create figure with latitude and temperature
def plot_latitude_temperature(latitudes, temperature, cartesian, spherical, radiative):
    """Plot the Cartesian, spherical and radiative profiles by latitude."""
    fig, ax = plt.subplots()
    ax.plot(latitudes, temperature, color='#0072B2', label='Initial warm Earth')
    ax.plot(latitudes, cartesian, '--', color='#D55E00', label='Basic diffusion')
    ax.plot(latitudes, spherical, '-.', color='#E69F00', label='With spherical correction')
    ax.plot(latitudes, radiative, ':', color='#009E73', label='With radiation')
    finish_figure(fig, ax, 'task1_terms.png', 'Latitude (degrees)', 'Temperature (C)',
                  'Task 1: Adding the terms one at a time')

def main():
    """Run the four lab tasks, print checks and save the plots."""
    task_1_solution()

    #Task 2
    print('\n---------Task 2---------')
    # First vary one input at a time and keep the other one at the default
    # Change one knob at a time to see what each does to the shape of the curve
    diffusion_trials = np.arange(0, 151, 30)
    emiss_trials = np.linspace(0, 1, 6)
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    colors = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#000000']
    for value, color in zip(diffusion_trials, colors):
        result = snowball_earth(warm, value, emissivity)
        axes[0].plot(plot_lats, result, color=color, label=f'{value:g}')
    for value, color in zip(emiss_trials, colors):
        if value == 0:  # zero outgoing radiation means it keeps heating
            result = snowball_earth(warm, diffusivity, value,
                                    years=task1_years, stop_at_steady=False)
            print(f'Emissivity 0: no equilibrium. {task1_years:,}-year mean = '
                  f'{global_mean(result):.1f} C')
            # Keep this off the equilibrium panels so the scale stays readable
            continue #skips rest of loop if the condition is true
        result = snowball_earth(warm, diffusivity, value)
        axes[1].plot(plot_lats, result, color=color, label=f'{value:.1f}')
    axes[0].set_title('Varying diffusivity (m²/s)')
    axes[1].set_title('Varying emissivity')
    axes[0].set_ylabel('Temperature (C)')
    for ax in axes:
        ax.set_xlabel('Latitude (degrees)')
        ax.legend()
        ax.grid(alpha=0.25)
    fig.tight_layout()
    save_plot(fig, 'task2_sweeps.png')

    # Try combinations and keep the smallest area-weighted RMSE from warm
    # Use larger steps for the grid search, then rerun the winner at 1 year
    tuning_step = 10 * dt
    # Keep swapping in the new profile any time the error gets smaller
    best_error = np.inf
    for trial_diffusion in np.arange(0, 151, 10):
        for trial_emiss in np.arange(0.2, 1.01, 0.05):
            result = snowball_earth(warm, trial_diffusion, trial_emiss,
                                    step_seconds=tuning_step)
            error = np.sqrt(global_mean((result - warm)**2))
            if error < best_error:
                best_error = error
                tuned_diffusion = trial_diffusion
                tuned_emiss = trial_emiss

    # Search again with smaller increments around the best pair so far
    diffusion_grid = np.arange(max(0, tuned_diffusion - 10),
                               min(150, tuned_diffusion + 10) + 1, 2)
    emiss_grid = np.arange(max(0.01, tuned_emiss - 0.05),
                          min(1, tuned_emiss + 0.05) + 0.001, 0.01)
    for trial_diffusion in diffusion_grid:
        for trial_emiss in emiss_grid:
            result = snowball_earth(warm, trial_diffusion, trial_emiss,
                                    step_seconds=tuning_step)
            error = np.sqrt(global_mean((result - warm)**2))
            if error < best_error:
                best_error = error
                tuned_diffusion = trial_diffusion
                tuned_emiss = trial_emiss
    best_profile = snowball_earth(warm, tuned_diffusion, tuned_emiss)
    best_error = np.sqrt(global_mean((best_profile - warm)**2))
    print(f'Best fit: diffusivity = {tuned_diffusion:g} m^2/s, '
          f'emissivity = {tuned_emiss:.2f}, RMSE = {best_error:.2f} C')

    fig, ax = plt.subplots()
    ax.plot(plot_lats, warm, color='#0072B2', label='Warm Earth reference')
    ax.plot(plot_lats, best_profile, '--', color='#D55E00', label='Tuned equilibrium')
    finish_figure(fig, ax, 'task2_warm_fit.png', 'Latitude (degrees)', 'Temperature (C)',
                  'Task 2: Fit to the warm-Earth profile')

    #Task 3
    print('\n---------Task 3---------')
    hot = np.full(npoints, 60.0)
    cold = np.full(npoints, -60.0)
    fig, ax = plt.subplots()
    # Same model settings each time so the starting profile is what matters here
    for initial, label, flash, color, line in [
        (hot, 'Hot start', False, '#D55E00', '-'),
        (cold, 'Cold start', False, '#0072B2', '--'),
        (warm, 'Flash freeze', True, '#009E73', ':'),
    ]:
        result = snowball_earth(initial, tuned_diffusion, tuned_emiss,
                                dynamic_albedo=True, flash_freeze=flash)
        # Count ice by area since a band near the equator covers more ground
        ice_cover = 100 * global_mean(result <= freeze_temp)
        print(f'{label}: mean {global_mean(result):.2f} C, ice cover {ice_cover:.1f}%')
        ax.plot(plot_lats, result, line, color=color, label=label)
    ax.axhline(freeze_temp, color='#555555', linewidth=1, label='Ice threshold')
    finish_figure(fig, ax, 'task3_initial_conditions.png', 'Latitude (degrees)',
                  'Temperature (C)', 'Task 3: Equilibria with ice feedback')

    #Task 4
    print('\n---------Task 4---------')
    gamma_up = np.linspace(0.4, 1.4, 21)
    # Walk back through the same sunlight values to see if we get the same temperatures
    gamma_down = gamma_up[::-1]
    temp = cold.copy()
    fig, ax = plt.subplots()

    # Carry the final temperature from one run to the next, including at 1.4
    for gammas, label, color, marker in [
        (gamma_up, 'Increasing sunlight', '#D55E00', 'o'),
        (gamma_down, 'Decreasing sunlight', '#0072B2', 's'),
    ]:
        means = []
        print(label)
        # Each new run starts where the last one left off
        for gamma in gammas:
            temp = snowball_earth(temp, tuned_diffusion, tuned_emiss,
                                  dynamic_albedo=True, gamma=gamma)
            means.append(global_mean(temp))
            ice_percent = 100 * global_mean(temp <= freeze_temp)
            print(f'  gamma = {gamma:.2f}: {means[-1]:6.2f} C, ice = {ice_percent:5.1f}%')
        ax.plot(gammas, means, marker=marker, markersize=4, color=color, label=label)
    finish_figure(fig, ax, 'task4_solar_hysteresis.png', 'Solar multiplier',
                  'Global mean temperature (C)', 'Task 4: Increasing and decreasing sunlight')
    plt.show()


if __name__ == '__main__':
    main()
