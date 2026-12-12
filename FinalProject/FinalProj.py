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
   #TODO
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
        track[n+1] = np.lingalg.solve(left_matrix,right_vector)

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