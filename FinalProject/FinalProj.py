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
print("------Validation Check-----")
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