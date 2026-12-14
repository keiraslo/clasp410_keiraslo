### Climate 410 Final Project: Modeling Hurrican Track Recurvature
### Keira Slocum

#Importing Neccessary Libraries
import numpy as np
import matplotlib.pyplot as plt

# 1: Effects of Trough Timing and Strength

# 1st part is E-W, 2nd part is N-S
# + x is E, -y is S and vice versa
start = np.array([420.0, 80]) #arbitrary starting point in km

#idealized ridge-only has a mostly westward track w/ slight northward component
#based off of subtropical steering (ex: Irma), can be seen in mariners guide
ridge_wind = np.array([-8.0,1.0]) #km/hr

#Trough baseline
# Selected values for the trough to be able to reverse the steering @ the origin
trough_wind = np.array([15.0,6])

#Matrix for trough effect with position
# row 1 is change in E wind and row 2 is change in N wind
#moving 100 km N adds 0.5 km/h eastward to local winds
#moving 100 km E -0.2 km/h from the northward wind

trough_matrix = np.array([
    [0.000, 0.005],
    [-0.002, 0.000],
]) #per hour

identity = np.eye(2) #https://numpy.org/devdocs//reference/generated/numpy.eye.html
dt = 0.25 #15min arrival time step
transition_hours = 12.0 # time for trough to reach max frac
main_hour = 72.0 #main cutoff threshold
end_hour = 144.0 #delayed turn cutoff threshold

def steering(time, arrival, strength):
    '''
    Calculating Steering Coeffs at a set time

    Parameters:
    time (float) : model time (hours)
    arrival (float): hour when trough begins influencing steering winds
    strength (float): trough strength relative to baseline. 1 is ridge-only. 1 is baseline

    Returns:
    A : array of 2x2 matrix of wind gradients in per hour
    b: array of E and N winds at coordinate origin in km/hr

    example use case
    A, b = steering(42,36,1.0) #trough is halfway
    np.round(A @ np.array([420, 80]) + b, 2)
    array ([-0.3,3.58])
    '''
    #before arrival: frac=0
    #linearly progresses
    frac = (time-arrival) / transition_hours

    if frac < 0:
        frac = 0.0
    elif frac > 1:
        frac = 1.0

    #ex: for a trough 2/5 through transition: 0.4 x 0.5 =0.2 of full pertubation effect
    influence = strength * frac

    #At any position local steering wind is A (@ position) + b
    A = influence * trough_matrix
    b = ridge_wind + influence * trough_wind
    return A,b

def simulate_track(arrival, strength, time_step=dt):
    '''
   Advances the hurriane with backwards Euler

   Parameters:
   arrival (float): hour when the trough begins to have an affect
   strength(float): trough strength wrt baseline
   time step(float): time step in hours (0.25 if empty)

   Returns:
   times (array): simulation time in hours
   track (array): E and N coords in km at each time
   turn_hour (float or None): Est hour when storm reverses from W to E while moving N
   turn_x (float or None): Estimated E coordinate of the turn in km

    example:
    times, track, turn_hour, turn_x = simulate_track(36,1.0)
    '''
    number_of_steps = round(end_hour/time_step)
    times = np.linspace(0, end_hour, number_of_steps +1)
    step_hours = times[1] - times[0]

    #store 1E and 1N coord at each time
    track = np.empty((len(times), 2))
    track[0] = start

    A,b = steering(times[0], arrival, strength)
    prev_wind = A @ track[0] + b

    #set to none until curvature
    turn_hour = None
    turn_x = None

    for n in range(number_of_steps):
        #backwards Euler
        A, b = steering(times[n+1], arrival, strength)

        # solve the 2x2 matrix for next position
        # (I - step_hours * A) @ next_position = position + step_hours * b
        left_matrix = identity - step_hours * A
        right_vector = track[n] + step_hours * b
        track[n+1] = np.linalg.solve(left_matrix,right_vector)

        #calculate steering at next pos
        next_wind = A @ track[n+1] + b

        #look for when E wind crosses zero
        if turn_hour is None and prev_wind[0] < 0 <= next_wind[0]:
            #est cross between steps
            change_in_east_wind = next_wind[0]
            frac = -prev_wind[0] / change_in_east_wind

            #only count reversal if storm is also moving North
            wind_at_turn = prev_wind + frac * (next_wind - prev_wind)

            if wind_at_turn[1] > 0:
                turn_hour = times[n] + frac * step_hours
                turn_x = track[n,0] + frac * (track[n+1,0]-track[n,0])

        prev_wind = next_wind
    return times, track, turn_hour, turn_x


# Check the ridge-only control and 1 trough run

# strength = 0 removes trough contribution for whole run
times, control_track, control_turn, _ = simulate_track(0,0.0) #underscore means ignore track x

#w/ constant ridge winds, position is start + time * wind
exact_track = start + times[:,None] * ridge_wind
position_error = np.linalg.norm(control_track - exact_track, axis=1)

print(f"Max error along the ridge-only track: {position_error.max():.2e} km")
print(f"Ridge only turn hour: {control_turn}")

#repeat a trough run w/ two step sizes to check the turning location
for step in [0.25, 0.125]:
    _,_, turn_hour, turn_x = simulate_track(36,1.0, time_step = step)

    if turn_hour is None:
        print(f"Step {step:g} h: no turn by hour {end_hour:g}")
    else:
        print(f"Step {step:g} h: turn at hour {turn_hour:.2f}, x = {turn_x:.2f} km")

#Running arrival times and strengths
#arrival from hour 12 to 60
arrival_times = list(range(12,61,4))

#generate stregths from 0.30x through 1.3c in steps of 0.05x
strengths = [number/100 for number in range(30,131,5)]

# rows are strengths and columns are arrival times
#store turning location coords only for storms that turn by hour 72
grid = np.full((len(strengths), len(arrival_times)), np.nan)
labels = []

early_count = 0
late_count = 0
no_turn_count = 0
# we have this loop 
for row, strength in enumerate(strengths):
    row_labels = []

    for column, arrival in enumerate(arrival_times):
        _,_, turn_hour, turn_x = simulate_track(arrival, strength)

        if turn_hour is None:
            row_labels.append("-")
            no_turn_count += 1

        elif turn_hour > main_hour:
            row_labels.append("L")
            late_count += 1

        else:
            #keep exact coords (for color scale for figure)
            #round only the number displayed in the cell
            grid[row, column] = turn_x
            row_labels.append(f"{turn_x:.0f}")
            early_count += 1
    labels.append(row_labels)

print(f"Total runs: {grid.size}")
print(f"Turn by hour {main_hour:g}: {early_count}")
print(f"Turn after hour {main_hour:g} and by hour {end_hour:g}: {late_count}")
print(f"No turn by hour {end_hour:g}: {no_turn_count}")

# Plotting the grid
#https://matplotlib.org/stable/gallery/images_contours_and_fields/image_annotated_heatmap.html


fig, ax = plt.subplots(figsize=(11, 10), layout="constrained")

# Cells with no turn by hour 72 show the gray background.
ax.set_facecolor("#e9edf2")
image = ax.imshow(grid, origin="lower", aspect="auto", cmap="viridis")

for row in range(len(strengths)):
    for column in range(len(arrival_times)):
        value = grid[row, column]
        text_color = "#17283c"

        # Use white text on the darker part of the color scale.
        if np.isfinite(value) and image.norm(value) < 0.65:
            text_color = "white"

        ax.text(
            column, row, labels[row][column],
            ha="center", va="center", fontsize=9, color=text_color,
        )

ax.set_xticks(range(len(arrival_times)))
ax.set_xticklabels(arrival_times)
ax.set_yticks(range(len(strengths)))
ax.set_yticklabels([f"{strength:.2f}×" for strength in strengths])

ax.set_xlabel("Trough arrival time (hours)")
ax.set_ylabel("Trough strength relative to baseline")
ax.set_title("Task 1 | Effects of Trough Timing and Strength")
fig.colorbar(image, ax=ax, label="Eastward coordinate at turn (km)")

ax.text(
    0, -0.08,
    "L = turn after hour 72 and by hour 144     — = no turn by hour 144",
    transform=ax.transAxes,
    fontsize=9,
)

plt.show()

# Part 1 Validation Check
print("Validation Check:")
#In the style of snowball earth lecture slides
# Test solver w/ one model term removed and then add back
arrival = 36
strength = 1.0
times, track, _, _ = simulate_track(arrival, strength)

max_residual = 0.0

for n in range(len(times) - 1):
    # Infer velocity from the displacement over the step.
    step_hours = times[n + 1] - times[n]
    track_velocity = (track[n + 1] - track[n]) / step_hours

    # Evaluate the prescribed wind at the end of the step.
    A, b = steering(times[n + 1], arrival, strength)
    steering_velocity = A @ track[n + 1] + b

    # The difference should be close to zero in both directions.
    residual = np.linalg.norm(track_velocity - steering_velocity)
    max_residual = max(max_residual, residual)

#expected output should be a residual close to 0
# because of float roundoff
# if valid, track satisfies backward euler
print(f"Maximum velocity residual: {max_residual:.2e} km/h")

#2: Giving the Trough a Moving Center
# How does trough speed affect whether and where a hurricane recurves?
# trough effect strongest at center and weaked w/ distance

# trough starts west and north of the hurricane
trough_start = np.array([-200.0, 320.0])

#this sets how quickly the trough influence falls off w/ distance from center
# at 220 km from center ~61% of the peak influence remains
trough_width = 220.0

trough_speeds = [6.0, 10.0, 14.0] #km/h E
fixed_strength = 1.0
task2_hours = 72.0

def moving_trough(time, storm_position, speed, strength):
    '''
    Calculates the moving trough's center and storm influence

    Parameters: 
    time (float): simulation time in hours
    storm_position (array): East and North storm coords in km
    speed (float): eastward trough speed in km/hr
    strength (float): Trough strength wrt baseline

    Returns:
    center (array): East and north coords of trough center in km
    influence (float): Trough strength scaled by a Gaussian-style distribution of distance weight.

    example:
    center, influence = moving_trough(24, start, 10.0, 1.0)
    '''
    #Move trough east at a constant speed
    center = trough_start + np.array([speed * time, 0.0])

    #Measure how far the storm is from the trough center
    distance = np.linalg.norm(storm_position - center)

    #apply peak strength at the center and reduce it farther away
    influence = strength * np.exp(-0.5*(distance/trough_width)**2)

    return center, influence

def simulate_moving_trough(speed, strength, time_step=dt):
    '''
    Simulate a hurricane track and locate its first eastward turn
    
        Parameters:
        speed (float): East speed of trough in km/hr
        strength (float): Trough strength wrt baseline.
        time_step (float): time step in hours, default dt, optional
    
        Returns:
        times (array): time in hrs
        storm_track (array): Eastward and Northward storm coords at each time in km
        trough_track (array): Eastward and Northward coords of the trough at each time in km
        turn_position (array, None): Eastward and Northward turn coords in km. None if no recurve

        example usage:
            times, storm, trough, hour, point = simulate_moving_trough(10.0, 1.0)
        
    '''
    number_of_steps = round(task2_hours / time_step)
    times = np.linspace(0.0, task2_hours, number_of_steps +1)
    step_hours = times[1] - times[0]

    storm_track = np.empty((len(times),2))
    trough_track = np.empty_like(storm_track)
    storm_track[0] = start

    center, influence = moving_trough(0.0, start, speed, strength)
    trough_track[0] = center
    previous_wind = ridge_wind + influence * (trough_matrix @ (start-center) + trough_wind)

    turn_hour = None
    turn_position = None

    for n in range(number_of_steps):
        #estimate trough influence using current storm position
        center, influence = moving_trough(times[n+1], storm_track[n], speed, strength)
        trough_track[n+1] = center

        #wind pertubation:
        # wind = ridge_wind + influence * (trough_matrix @ (position-center) + trough_wind)
        # rearrange into wind = A @ position + b for the matrix solve

        A = influence * trough_matrix
        b = ridge_wind + influence * trough_wind - A @ center

        left_matrix = identity - step_hours * A
        right_vector = storm_track[n] + step_hours * b
        storm_track[n+1] = np.linalg.solve(left_matrix, right_vector)

        #recalculate the local wind at the updated storm location
        # use the wind to diagnose direction at each point
        _, updated_influence = moving_trough(times[n+1], storm_track[n+1], speed, strength)
        next_wind = ridge_wind + updated_influence * (trough_matrix @ (storm_track[n+1] - center)+trough_wind)

        #use the same recurve criterion as task 1
        if turn_hour is None and previous_wind[0] < 0 <= next_wind[0]:
            frac = -previous_wind[0] / (next_wind[0] - previous_wind[0])
            north_at_turn = previous_wind[1] + frac * (next_wind[1]-previous_wind[1])

            if north_at_turn > 0:
                turn_hour = times[n] + frac * step_hours
                turn_position = storm_track[n] + frac * (storm_track[n+1] - storm_track[n])
        previous_wind = next_wind

    return times, storm_track, trough_track, turn_hour, turn_position

# Run simulation and plot tracks

fig, ax = plt.subplots(figsize=(9, 6), layout="constrained")

# Plot the exact ridge-only track over the same time window.
control_times = np.linspace(0.0, task2_hours, round(task2_hours / dt) + 1)
control = start + control_times[:, None] * ridge_wind
ax.plot(control[:, 0], control[:, 1], "--", color="gray", label="Ridge only")

for speed in trough_speeds:
    times, storm, trough, turn_hour, turn_position = simulate_moving_trough(
        speed, fixed_strength
    )

    # Plot the hurricane track for this trough speed.
    line, = ax.plot(
        storm[:, 0], storm[:, 1],
        label=f"Trough speed {speed:g} km/h",
    )

    # Find the smallest distance between the hurricane and trough centers.
    distance = np.linalg.norm(storm - trough, axis=1)
    closest = np.argmin(distance)
    print(
        f"{speed:g} km/h: closest approach {distance[closest]:.1f} km "
        f"at hour {times[closest]:.1f}"
    )

    # Mark the first eastward turn with an open circle.
    if turn_position is None:
        print(f"  No recurvature by hour {task2_hours:g}")
    else:
        print(f"  Turn at hour {turn_hour:.2f}, x = {turn_position[0]:.1f} km")
        ax.scatter(
            turn_position[0], turn_position[1],
            facecolor="white", edgecolor=line.get_color(), zorder=4,
        )

# Mark the starting positions of the hurricane and trough.
ax.scatter(start[0], start[1], color="black", label="Hurricane start", zorder=5)

trough_x, trough_y = trough_start
ax.scatter(trough_x, trough_y, marker="x", color="black",
           label="Trough start", zorder=5)

# Draw a horizontal arrow starting just to the right of the trough marker.
ax.annotate(
    "",
    xy=(trough_x + 110, trough_y),
    xytext=(trough_x + 10, trough_y),
    arrowprops={"arrowstyle": "->", "color": "black"},
)

# Center the label above the arrow.
ax.annotate(
    "Trough moves east",
    xy=(trough_x + 60, trough_y),
    xytext=(0, 8),
    textcoords="offset points",
    ha="center",
    va="bottom",
)

ax.set_xlabel("Eastward coordinate (km)")
ax.set_ylabel("Northward coordinate (km)")
ax.set_title("Task 2 | Hurricane Tracks with a Moving Trough")
ax.legend()

plt.show()

# Part 2 Validatio Check
print("Part 2 Validation Check")
time = 24.0       # hours
speed = 10.0      # km/h eastward
strength = 1.0

# After 24 hours, the trough has moved 240 km east.
center = trough_start + np.array([240.0, 0.0])

# Each case gives the position relative to the trough center and
# the expected influence from exp(-0.5 * (distance / trough_width)**2).
test_cases = [
    ("At the center",       0.0,                1.0),
    ("One width north",     trough_width,       np.exp(-0.5)),
    ("One width south",    -trough_width,       np.exp(-0.5)),
    ("Two widths north",    2 * trough_width,   np.exp(-2.0)),
]

print("Distance-Decay Check")

for label, north_offset, expected in test_cases:
    storm_position = center + np.array([0.0, north_offset])
    _, influence = moving_trough(time, storm_position, speed, strength)

    print(f"{label}: calculated = {influence:.4f}, expected = {expected:.4f}")

    # Expected: all four calculated values match the reference values.
    #https://numpy.org/devdocs/reference/generated/numpy.isclose.html
    assert np.isclose(influence, expected), f"Distance-decay check failed: {label}"

# 3: Test sensitivity to starting latitude
# Can a small vertical (N-S shift) in hurricane origin change whether it recurves under same trough conditions?
# 3: Test sensitivity to starting latitude.
# Can a north-south shift in the hurricane's starting position
# change whether it recurves under the same trough conditions?

def simulate_moving_trough(speed, strength, time_step=dt, initial_position=None):
    '''
    Simulate a hurricane track and locate its first eastward turn again, BUT with different starting point

    Parameters:
    speed (float): East speed of trough in km/hr
    strength (float): Trough strength wrt baseline.
    time_step (float): time step in hours, default dt, optional
    initial_position (array or None): Starting coordinates in km ,optional

    Returns:
    times (array): time in hrs
    storm_track (array): Eastward and Northward storm coords at each time in km
    trough_track (array): Eastward and Northward coords of the trough at each time in km
    turn_position (array, None): Eastward and Northward turn coords in km. None if no recurve

    ex use:
        south = start + np.array([0.0, -50.0])
        times, storm, trough, hour, point = simulate_moving_trough(10.0, 0.70, initial_position = south)
    '''

    # Use the original Task 2 starting point unless another is supplied.
    if initial_position is None:
        initial_position = start

    number_of_steps = round(task2_hours / time_step)
    times = np.linspace(0.0, task2_hours, number_of_steps + 1)
    step_hours = times[1] - times[0]

    storm_track = np.empty((len(times), 2))
    trough_track = np.empty_like(storm_track)
    storm_track[0] = initial_position

    # Calculate the steering wind at this run's starting position.
    center, influence = moving_trough(times[0], storm_track[0], speed, strength)
    trough_track[0] = center
    previous_wind = ridge_wind + influence * (
        trough_matrix @ (storm_track[0] - center) + trough_wind
    )

    # These stay None if no turn is detected during the run.
    turn_hour = None
    turn_position = None

    for n in range(number_of_steps):
        # Calculate the trough influence using the current storm position
        # and the trough's position at the end of this step.
        center, influence = moving_trough(
            times[n + 1], storm_track[n], speed, strength
        )
        trough_track[n + 1] = center

        # Hold that influence fixed while solving the 2 × 2 matrix system
        # for the hurricane's next position.
        A = influence * trough_matrix
        b = ridge_wind + influence * trough_wind - A @ center

        left_matrix = identity - step_hours * A
        right_vector = storm_track[n] + step_hours * b
        storm_track[n + 1] = np.linalg.solve(left_matrix, right_vector)

        # Recalculate the steering wind at the new storm position.
        _, updated_influence = moving_trough(
            times[n + 1], storm_track[n + 1], speed, strength
        )
        next_wind = ridge_wind + updated_influence * (
            trough_matrix @ (storm_track[n + 1] - center) + trough_wind
        )

        # Look for the first change from westward to eastward motion.
        if turn_hour is None and previous_wind[0] < 0 <= next_wind[0]:
            # Estimate where within this step the eastward wind crosses zero.
            fraction = -previous_wind[0] / (next_wind[0] - previous_wind[0])
            north_at_turn = previous_wind[1] + fraction * (
                next_wind[1] - previous_wind[1]
            )

            # Count the turn only if the storm is also moving north.
            if north_at_turn > 0:
                turn_hour = times[n] + fraction * step_hours
                turn_position = storm_track[n] + fraction * (
                    storm_track[n + 1] - storm_track[n]
                )

        previous_wind = next_wind

    # Return after completing the whole track, even if no turn occurred.
    return times, storm_track, trough_track, turn_hour, turn_position


# 5 starting positions × 3 trough speeds × 3 trough strengths = 45 runs.
# Negative offsets move the starting point south. Positive offsets move it north.
offsets = [-100, -50, 0, 50, 100]  # km
strengths_part3 = [0.40, 0.70, 1.00]

# Each panel is one strength. Rows are speeds and columns are offsets.
# NaN remains in a cell if no turn occurs by the end of the simulation.
shape = (len(strengths_part3), len(trough_speeds), len(offsets))
turn_coords = np.full(shape, np.nan)

for panel, strength in enumerate(strengths_part3):
    for row, speed in enumerate(trough_speeds):
        for column, offset in enumerate(offsets):
            # Change only the north-south coordinate of the starting point.
            initial_pos = start + np.array([0.0, offset])

            _, _, _, _, turn_position = simulate_moving_trough(
                speed,
                strength,
                initial_position=initial_pos,
            )

            if turn_position is not None:
                # Store the east-west coordinate of the turn.
                turn_coords[panel, row, column] = turn_position[0]


# Create the figure once, after all 45 runs are complete.
fig, axes = plt.subplots(
    1, len(strengths_part3), figsize=(12, 4), layout="constrained"
)

# Use the same color range in all panels so their colors are comparable.
valid_coordinates = turn_coords[np.isfinite(turn_coords)]
color_limits = {}

if valid_coordinates.size > 0:
    color_limits = {
        "vmin": valid_coordinates.min(),
        "vmax": valid_coordinates.max(),
    }

for panel, ax in enumerate(axes):
    ax.set_facecolor("#e9edf2")

    # Mask the missing values so gray shows through in runs with no turn.
    panel_data = np.ma.masked_invalid(turn_coords[panel])
    image = ax.imshow(
        panel_data,
        origin="lower",
        aspect="auto",
        cmap="YlGnBu",
        **color_limits,
    )

    for row in range(len(trough_speeds)):
        for column in range(len(offsets)):
            value = turn_coords[panel, row, column]

            # A dash marks a run with no turn by the end of the simulation.
            label = "—"
            color = "black"

            if np.isfinite(value):
                label = f"{value:.0f}"
                if image.norm(value) > 0.6:
                    color = "white"

            ax.text(
                column, row, label,
                ha="center", va="center", color=color,
            )

    ax.set_xticks(range(len(offsets)), offsets)
    ax.set_yticks(range(len(trough_speeds)), trough_speeds)
    ax.set_xlabel("North–south starting offset (km)")
    ax.set_title(f"Trough strength {strengths_part3[panel]:.2f}×")

axes[0].set_ylabel("Trough speed (km/h)")

if valid_coordinates.size > 0:
    fig.colorbar(image, ax=axes, label="Eastward coordinate at turn (km)")

fig.suptitle("Task 3 | Sensitivity to Hurricane Starting Position")
fig.supxlabel(f"— = no turn by hour {task2_hours:g}", fontsize=9)

plt.show()

# 4: Hurricane tracks on gridded wind field
# How does wind-grid spacing affect if, when, and where the model recurves
# based on lagrangian transport example from class and bilinear interpolation

def direct_wind(time, position, speed, strength):
    '''
    Evaluate steering wind DIRECTLY at given position

    Parameters:
    time (float): time in hrs
    position (array): E and N coords in km
    Speed (float): E trough speed in km/hr
    strength (float): trough strength wrt baseline

    Returns:
    array: E and N steering wind components in km/hr

    Example:
    wind = direct_wind(24, startm 10.0, 1.0)
    
    '''
    center, influence = moving_trough(time, position, speed, strength)

    return ridge_wind + influence * (
        trough_matrix @ (position-center) + trough_wind
    )

def gridded_wind(time,position,speed,strength,spacing):
    '''
    Evaluate steering wind by BILINEAR INTERPOLATION

    Parameters:
    time (float): time in hrs
    position (array): E and N coordinates
    speed (float): E trough speed
    strength (float):  trough strength
    spacing (float): distance between neighboring grid points in km. >0

    Returns:
    array: E and N steering components in km/hr

    Example usage:
    wind = gridded_wind(24, start, 10.0, 1.0, spacing = 100)
    '''
    x,y = position

    #find SW corner of cell with storm
    #np.floor puts negative coords in correct cells
    x_west = np.floor(x/spacing) * spacing
    y_south = np.floor(y/spacing) * spacing
    x_east = x_west + spacing
    y_north = y_south + spacing

    #fractions for how far the storm is across grid
    x_frac = (x-x_west) / spacing
    y_frac = (y-y_south) / spacing

    #sample the steering field at all 4 corners
    southwest = direct_wind(time, np.array([x_west, y_south]), speed, strength)
    southeast = direct_wind(time, np.array([x_east, y_south]), speed, strength)
    northwest = direct_wind(time, np.array([x_west, y_north]), speed, strength)
    northeast = direct_wind(time, np.array([x_east, y_north]), speed, strength)

    #interpolate W to E along each edge. then interpolate S to N
    south_wind = (1 - x_frac) * southwest + x_frac * southeast
    north_wind = (1 - x_frac) * northwest + x_frac * northeast
    return (1 - y_frac) * south_wind + y_frac * north_wind

#Check the interpolation and advance tracks

# At a grid node, interpolation should return the wind at that node.
test_point = np.array([200.0, 100.0])  # On the 100 km grid.
expected_wind = direct_wind(24.0, test_point, 10.0, 1.0)
calculated_wind = gridded_wind(24.0, test_point, 10.0, 1.0, 100.0)

# Expected output: zero or a value close to floating-point roundoff.
print("Grid-node wind error (km/h):", np.linalg.norm(calculated_wind - expected_wind))
assert np.allclose(calculated_wind, expected_wind)


def simulate_part4(speed, strength, offset, spacing=None):
    '''
    Advance the storm with midpoint stepping and record its first turn

    Parameters:
    speed (float): eastward speed of trough in km/hr
    strength (float): trough strength
    offset (float): N-S shift from origin in km
    spacing (float, None): wind-grid spacing in km. None = directly evaluated

    Returns:
    track (array): E and N storm coords at each timestep in km
    turn_hour (float, None): Hour of first recurve
    turn_position (array, None): E and N coords for curvature position

    Example use case:
    track, hour, point = simulate_part4(10.0, 1.0, offset=0, spacing=100)
    '''
    number_of_steps = round(task2_hours / dt)
    times = np.linspace(0.0, task2_hours, number_of_steps + 1)
    h = times[1] - times[0]

    track = np.empty((len(times), 2))
    track[0] = start + np.array([0.0, offset])

    def wind_at(time, position):
        '''
        '''
        # None selects the direct wind as the reference.
        if spacing is None:
            return direct_wind(time, position, speed, strength)

        return gridded_wind(time, position, speed, strength, spacing)

    previous_wind = wind_at(times[0], track[0])
    turn_hour = None
    turn_position = None

    for n in range(number_of_steps):
        # Estimate a midpoint position, then use the wind there
        # to advance the storm over the full time step.
        midpoint_position = track[n] + (h / 2) * previous_wind
        midpoint_wind = wind_at(times[n] + h / 2, midpoint_position)
        track[n + 1] = track[n] + h * midpoint_wind

        next_wind = wind_at(times[n + 1], track[n + 1])

        # Use the same recurvature criterion as in Tasks 2 and 3.
        if turn_hour is None and previous_wind[0] < 0 <= next_wind[0]:
            fraction = -previous_wind[0] / (next_wind[0] - previous_wind[0])
            north_at_turn = previous_wind[1] + fraction * (
                next_wind[1] - previous_wind[1]
            )

            if north_at_turn > 0:
                turn_hour = times[n] + fraction * h
                turn_position = track[n] + fraction * (track[n + 1] - track[n])

        previous_wind = next_wind

    return track, turn_hour, turn_position

# Vary grid spacing (3 cases) and compare tracks
# keep trough speed constant
# from task 3: original start recurved at 0.70c
# ^but the start 50km S showed no turn by 72 hrs
# Use the same trough speed in every case.
# The two 0.70× cases bracket the change in outcome seen in Task 3.
speed = 10.0
cases = [
    ("Baseline case", 1.00, 0),
    ("Weaker trough, original start", 0.70, 0),
    ("Weaker trough, 50 km south", 0.70, -50),
]
spacings = [25, 100, 200]

fig, axes = plt.subplots(
    1, len(cases), figsize=(14, 5), sharex=True, sharey=True,
    layout="constrained"
)

for ax, (title, strength, offset) in zip(axes, cases):
    direct_track, direct_hour, direct_turn = simulate_part4(
        speed, strength, offset
    )

    ax.plot(
        direct_track[:, 0], direct_track[:, 1],
        "--", color="black", label="Direct wind",
    )

    if direct_turn is not None:
        ax.scatter(*direct_turn, facecolor="white", edgecolor="black", zorder=5)

    print(f"\n{title}")
    if direct_turn is None:
        print(f"Direct wind: no turn by hour {task2_hours:g}")
    else:
        print(f"Direct wind: turn at {direct_hour:.2f} h, x = {direct_turn[0]:.1f} km")

    for spacing in spacings:
        track, turn_hour, turn_position = simulate_part4(
            speed, strength, offset, spacing
        )
        line, = ax.plot(track[:, 0], track[:, 1], label=f"{spacing} km grid")

        # Compare positions at matching times over the whole simulation.
        track_error = np.linalg.norm(track - direct_track, axis=1)
        print(f"  {spacing:3d} km grid: max track separation {track_error.max():.1f} km")

        if turn_position is None:
            print(f"    No turn by hour {task2_hours:g}")
        else:
            ax.scatter(
                *turn_position, facecolor="white",
                edgecolor=line.get_color(), zorder=5
            )
            print(f"    Turn at {turn_hour:.2f} h, x = {turn_position[0]:.1f} km")

            if direct_turn is not None:
                shift = turn_position[0] - direct_turn[0]
                print(f"    Eastward shift from direct wind: {shift:+.1f} km")

    ax.set_title(title)
    ax.set_xlabel("Eastward coordinate (km)")

axes[0].set_ylabel("Northward coordinate (km)")
axes[0].legend()
fig.suptitle("Part 4 | Effect of Wind-Grid Spacing on Hurricane Tracks")
plt.show()

