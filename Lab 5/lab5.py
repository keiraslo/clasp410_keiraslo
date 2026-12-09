# Lab 5: Groundwater Contamination
# Keira Slocum Climate 410

#importing libraries
import numpy as np
import matplotlib.pyplot as plt

#Part 1: Aquifer Setup
dx = 1000 #E-W
dy = 1000 #N-S

x=np.arange(0,20000+dx,dx)
y=np.arange(0,10000+dy,dy)

#groundwater potential
phi = np.full((len(y),len(x)),np.nan)
print(phi.shape)

#Check: shape should be 11,21

phi[0, 0] = 967
phi[3, 0] = 985
phi[6, 0] = 1000
phi[8, 0] = 990

# East edge: column 20
phi[1, 20] = 965
phi[4, 20] = 995
phi[9, 20] = 970

#check: should be 985 and 995 respectively
print(phi[3, 0])  
print(phi[4, 20])  


#Boundary edges
#First run, use straight lines between the wells. Then use nearest measurements 
# and connect corner values

#Filling in E-W columns 
# source: https://numpy.org/doc/stable/reference/generated/numpy.interp.html

phi[:, 0] = np.interp(y, [0, 3000, 6000, 8000], [967, 985, 1000, 990])
phi[:, -1] = np.interp(y, [1000, 4000, 9000], [965, 995, 970])

#Filling in N-S rows

#South w/ connecting corners
phi[0, :] = np.linspace(phi[0, 0], phi[0, -1], len(x))
#linspace is used instread of interp because we want to connect the corners, not just the wells

#North w/ corners
phi[-1, :] = np.linspace(phi[-1, 0], phi[-1, -1], len(x))

#Check: 973 and 171 respectively
print("West edge at 1 km north:", phi[1, 0])  # 973.0
print("Unfilled points:", np.isnan(phi).sum())  # 171

#interior potentials function
#neighbors system
def solve_potential(phi):
    '''
    Solve for the interior points of a grid of groundwater potential values using a finite difference method.
    Parameters:
    phi (numpy.ndarray): A 2D array representing the grid of groundwater potential values,
    returns:
    numpy.ndarray: A 2D array with the interior points filled in with calculated values

    example usage:
    solved_phi = solve_potential(phi)
   '''
    # Work on a copy
    result = phi.copy()
    rows, cols = result.shape

    # Give each inside point a number. Edge points keep the label -1
    point_number = np.full((rows, cols), -1)
    count = 0

    #then, use a nested for loop to assign numbers to the interior points
    for row in range(1, rows - 1):
        for col in range(1, cols - 1):
            point_number[row, col] = count
            count = count + 1

    # A holds the coefficients
    # b holds the right side of each equation
    A = np.zeros((count, count))
    b = np.zeros(count)

    #then, use a nested for loop to set up the equations for each interior point
    for row in range(1, rows - 1):
        for col in range(1, cols - 1):
            equation = point_number[row, col]
            A[equation, equation] = 4

            #create a list of the four neighbors (north, south, east, west) of the current point
            neighbors = [
                (row - 1, col),  # south
                (row + 1, col),  # north
                (row, col - 1),  # west
                (row, col + 1),  # east
            ]

            #use a for loop to iterate through the neighbors and set up the equations
            for neighbor_row, neighbor_col in neighbors:
                neighbor_number = point_number[neighbor_row, neighbor_col]

                if neighbor_number == -1:
                    # This is a known edge value
                    b[equation] = b[equation] + result[neighbor_row, neighbor_col]
                else:
                    # This is another unknown inside point
                    A[equation, neighbor_number] = -1

    # Solve the equations, then put each answer back on the grid.
    answers = np.linalg.solve(A, b)

    for row in range(1, rows - 1):
        for col in range(1, cols - 1):
            equation = point_number[row, col]
            result[row, col] = answers[equation]

    return result


# Run the function on your lab grid
solved_phi = solve_potential(phi)

# Part 1: Validation Check
# Check: the solver should preserve the edge values (Should output True)
print("South edge:", np.allclose(solved_phi[0, :], phi[0, :]))      
print("North edge:", np.allclose(solved_phi[-1, :], phi[-1, :]))  
print("West edge:", np.allclose(solved_phi[:, 0], phi[:, 0]))     
print("East edge:", np.allclose(solved_phi[:, -1], phi[:, -1]))  

# Check: each inside point should match its four-neighbor average
points_passed = 0

#use for loops to iterate through the interior points and check if they match the average of their four neighbors
for row in range(1, len(y) - 1):
    for col in range(1, len(x) - 1):
        south = solved_phi[row - 1, col]
        north = solved_phi[row + 1, col]
        west = solved_phi[row, col - 1]
        east = solved_phi[row, col + 1]

        average = (south + north + west + east) / 4
        difference = abs(solved_phi[row, col] - average)

        #if the difference is less than 0.000001, increment the points_passed counter
        if difference < 0.000001:
            points_passed = points_passed + 1

#should be 171
print("Inside points that passed:", points_passed) 

# ----------------------------------------------------------------------
# Part 2: Groundwater Flow

#global variables
g = 9.81 #m/s^2
K=0.125#Midpoint of the range from the lab documentation

#calculating gradients
#axis = 1 means to move across the columns and axis = 0 means move across rows
slope_x = np.gradient(solved_phi, dx, axis=1)
slope_y = np.gradient(solved_phi, dy, axis=0)

#Darcy's Law: q = -K * grad(phi)
qx = -(K/g) * slope_x #E-W flow
qy = -(K/g) * slope_y #N-S flow

#shapes should be the same as phi.shape
print("Shape of qx:", qx.shape)
print("Shape of qy:", qy.shape)

#Plotting the flow vectors
# from https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.quiver.html

plt.figure(figsize=(10, 5))

plt.contour(x / 1000, y / 1000, solved_phi)
plt.quiver(x / 1000, y / 1000, qx, qy)

plt.plot(2.5, 7.5, "r*", markersize=12, label="Spill")
plt.plot([7, 15], [0, 0], "b-", linewidth=3, label="Town well")

plt.xlabel("Easting (km)")
plt.ylabel("Northing (km)")
plt.title("Groundwater potential and flow")
plt.axis("equal")
plt.legend()
plt.show()

# ------------------------------------------------------------------------
# Part 3: Contamination spill source flow
spill_x = 2500
spill_y = 7500

#average flow at the spill location
spill_qx = (qx[7, 2] + qx[7, 3] + qx[8, 2] + qx[8, 3]) / 4
spill_qy = (qy[7, 2] + qy[7, 3] + qy[8, 2] + qy[8, 3]) / 4

print("E-W flow at the spill:", spill_qx)
print("N-S flow at the spill:", spill_qy)

#Defining a function for the flow at that point
def flow_at_source(flow_grid, x_pos, y_pos):
    '''
    Calculate the average flow at a specific point in a flow grid
    Parameters:
    flow_grid (numpy.ndarray): A 2D array representing the flow grid
    x_pos (int): The x-coordinate of the point in the grid
    y_pos (int): The y-coordinate of the point in the grid
    Returns:
    A tuple containing the average E-W flow and N-S flow at the specified point
    example usage:
    avg_qx, avg_qy = flow_at_source(flow_grid, x_pos, y_pos)
    '''

    #find row and column at SW corner
    col = int(x_pos / dx)
    row = int(y_pos / dy)

    east_frac = (x_pos - x[col]) / dx
    north_frac = (y_pos - y[row]) / dy

    southwest = flow_grid[row, col]
    southeast = flow_grid[row, col + 1]
    northwest = flow_grid[row + 1, col]
    northeast = flow_grid[row + 1, col + 1]

    south = southwest + east_frac * (southeast - southwest)
    north = northwest + east_frac * (northeast - northwest)

    return south + north_frac * (north - south)


print ("E-W flow at the spill:", flow_at_source(qx, spill_x, spill_y))
print ("N-S flow at the spill:", flow_at_source(qy, spill_x, spill_y))

#-------------------------------------------------------------------------------
# Step 4: Spill Pathing w/ Time steps
#moving spill w/ time step

#secs per day = time step size
secs_per_day = 24 * 60 * 60
dt = secs_per_day/2

max_days = 20000
max_steps = int(max_days * secs_per_day / dt)

x_pos = spill_x
y_pos = spill_y
time = 0

#set threshold limit for the steps
outcome = "reached step limit"

path_x = [spill_x]
path_y = [spill_y]

for step in range(max_steps):
    #search for flow at current position
    u = flow_at_source(qx, x_pos, y_pos)
    v = flow_at_source(qy, x_pos, y_pos)

    #Update position (new pos = old pos _ speed * dt)
    new_x = x_pos + u * dt
    new_y = y_pos + v * dt

    #check the first move 1 time
    if step == 0:
        print("first step (m):", round(new_x, 2), round(new_y, 2))

    #check s edge
    if new_y <= 0:
        #debugging lines :/
        print("Position before crossing:", x_pos, y_pos)
        print("Position after crossing:", new_x, new_y)
        print("Days before crossing:", time / (24 * 60 * 60))
        #find distance spill step crosses y=0
        frac = y_pos / (y_pos - new_y)
        cross_x = x_pos + frac * (new_x - x_pos)
        cross_time = time + frac * dt

        #for making figures later
        path_x.append(cross_x)
        path_y.append(0)

        if 7000 <= cross_x <= 15000:
            outcome = "The spill reached the town well at x = {:.2f} m after {:.2f} days.".format(cross_x, cross_time / (24 * 60 * 60))
        else:
            outcome = "The spill crossed the at x = {:.2f} m after {:.2f} days, but did not reach the town well (left the grid).".format(cross_x, cross_time / (24 * 60 * 60))
        break
    #stop is spill leaves the grid not through s edge
    if new_x < x[0] or new_x > x[-1] or new_y > y[-1]:
        outcome = "The spill left the grid at x = {:.2f} m, y = {:.2f} m after {:.2f} days.".format(new_x, new_y, time / (24 * 60 * 60))
        break
    #establish new positions as the new start
    x_pos = new_x
    y_pos = new_y

    #more lines for figures
    path_x.append(x_pos)
    path_y.append(y_pos)

    time = time + dt

#dont put this inside the loop... oops
print(outcome)

#--------------------------------------------------------------------------------
# Part 5: Vary K throughout the range
#copying previous part
# Part 5: Test different hydraulic conductivity values

def run_conductivity_case(test_K):
    '''
    Run a simulation of the spill pathing for a given hydraulic conductivity value.
    Parameters: 
    test_K (float): The hydraulic conductivity value to test
    Returns:
    The time in days for the spill to reach the south edge, or None if
    '''
    # Use the same potential slopes from Part 2
    # Recalculate the flow for this value of K
    test_qx = -(test_K / g) * slope_x
    test_qy = -(test_K / g) * slope_y

    # Start each run back at the spill
    x_pos = spill_x
    y_pos = spill_y
    time = 0

    for step in range(max_steps):
        u = flow_at_source(test_qx, x_pos, y_pos)
        v = flow_at_source(test_qy, x_pos, y_pos)

        new_x = x_pos + u * dt
        new_y = y_pos + v * dt

        if new_y <= 0:
            frac = y_pos / (y_pos - new_y)
            cross_x = x_pos + frac * (new_x - x_pos)
            cross_time = time + frac * dt
            days = cross_time / secs_per_day

            print("South-edge crossing in meters east:", round(cross_x, 2))
            print("Time to south edge in days:", round(days, 2))

            if 7000 <= cross_x <= 15000:
                print("The spill reached the town well")
                return days
            else:
                print("The spill crossed outside the town well")
                return None

        if new_x < x[0] or new_x >= x[-1] or new_y >= y[-1]:
            print("The spill left the grid through another edge")
            return

        x_pos = new_x
        y_pos = new_y
        time = time + dt

    print("Reached the step limit")


print("\nPart 5: Effect of hydraulic conductivity")

for test_K in [0.05, 0.125, 0.20]:
    print("\nK =", test_K, "m/s")
    run_conductivity_case(test_K)

# --------------------------------------------------------------------------------
# Part 6: Plotting the spill path

# Step 4 saved the path in meters convert to kilometers for the map
path_east = np.array(path_x) / 1000
path_north = np.array(path_y) / 1000

#https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.scatter.html
#https://matplotlib.org/stable/gallery/misc/zorder_demo.html
plt.figure(figsize=(9, 5))
# Show the groundwater potential behind the path
plt.contour(x / 1000, y / 1000, solved_phi,
            levels=7, colors="gray", linewidths=0.8, alpha=0.4)

# Show the seven wells used to measure potential
well_x = [0, 0, 0, 0, 20, 20, 20]
well_y = [0, 3, 6, 8, 1, 4, 9]

plt.scatter(well_x, well_y, s=25, facecolors="white",
            edgecolors="gray", label="Measurement wells", zorder=4)
plt.plot(path_east, path_north, color="darkorange", linewidth=2,
         label="Modeled spill path")
plt.plot(spill_x / 1000, spill_y / 1000, "r*", markersize=12,
         label="Spill source")
plt.plot([7, 15], [0, 0], "b-", linewidth=3, label="Town well")
plt.plot(path_east[-1], path_north[-1], "ko", label="Path endpoint")

plt.xlabel("Easting (km)")
plt.ylabel("Northing (km)")
plt.title(f"Modeled spill path for K = {K:g} m/s")
plt.gca().set_aspect("equal", adjustable="box")
plt.xlim(0, 20)
plt.ylim(-0.75, 10)
plt.grid(alpha=0.3)
plt.legend()
plt.tight_layout()
plt.show()