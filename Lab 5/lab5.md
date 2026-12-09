# Lab 5: Groundwater Contamination
## Keira Slocum, Climate 410

## Overall Approach

To estimate how much time the town has before the spill reaches its
well, I first needed to figure out which way the groundwater was moving.
I used the seven measured potentials from the lab handout to estimate
the potential across the aquifer. From that grid, I could calculate
the flow and follow a particle from the spill to the edge of the model.

I used the midpoint hydraulic conductivity for the main estimate.
Since the handout gives a range for conductivity, I also ran the model
at both ends of that range to see how much the arrival time could
change.

## Task 1 — Groundwater Potential and Flow

### Approach

I used a grid with 1 km spacing because all seven measurement wells
could be placed directly on grid points. The wells were on the east
and west edges, so I interpolated between the measurements on each
side. Beyond the end wells, I used the nearest measured value. I then
connected the corner values along the north and south edges. This gave
me a fixed potential at every boundary point before solving for the
interior.

Following Lecture 13, I assumed steady flow with no source or sink at
the interior points. For this square grid, that means each interior
potential should equal the average of its four neighbors. I wrote
one equation per interior point. For example, the first point inside
the southwest corner has two known neighbors on the edge and two
unknown neighbors inside the grid. I put the known values on the
right side of the equation and solved for the unknown values together.

Once I had the potential everywhere, I used Darcy's law from Lecture
11 to calculate how strongly the water flows east–west and north–south.
I divided the potential differences by the grid spacing in meters to
get the slopes. The minus sign in Darcy's law makes the flow point
toward lower potential.

### Results

The solver passed both grid checks. All four edges kept their
assigned values, and all 171 interior points matched their
four-neighbor averages within \(10^{-6}\) m²/s².

Figure 1 shows contours near 995 m²/s² around the western wells and
contours closer to 970 m²/s² near the south edge. At the spill, the
eastward flow component was about seven times as large as the
southward component, so I expected the spill to start out moving
mostly east. Farther down the map, the arrows point more directly
south, which helps explain why the path turns toward the well.

![Groundwater potential and flow](lab5-groundwater-flow.png)

*Figure 1. Groundwater potential contours in m²/s² and flow arrows
for K = 0.125 m/s. Open circles mark the measurement wells.*

## Task 2 — Spill Path and Arrival Time

### Approach

The spill starts at 2.5 km east and 7.5 km north, between grid points.
I interpolated from the four surrounding points to estimate the flow
there. Because the starting point is exactly halfway between the
four corners, I could check the interpolation against a simple
four-point average. The two calculations agreed.

I then used the interpolated Darcy discharge as the particle speed
and moved the particle with forward Euler. After every move, I
calculated the flow again at the particle's new position so the path
could turn as it traveled. I counted the spill as reaching the well
if it crossed the south edge between 7 and 15 km east. Since a time
step can carry the particle past the edge, I used the fraction of
the last step needed to reach it to estimate the crossing position
and arrival time.

### Results

At the midpoint conductivity of 0.125 m/s, the spill reached the
well after **4,127.01 days, or about 11.3 years**. Figure 2 shows the
path heading east first, then turning south and reaching the well at
**7.58 km east**, close to the western end of the well segment.

I first ran the model with a one-day step and then cut the step in
half to check how much the numerical result depended on step size.
The arrival changed by 0.48 days and the crossing moved by 0.79 m.
Since both runs reached nearly the same point at nearly the same
time, I used the half-day step for the conductivity comparison.

![Modeled spill path](lab5-spill-path.png)

*Figure 2. Modeled spill path for K = 0.125 m/s. The orange line
starts at the red star and reaches the blue well segment at the
black dot.*

## Task 3 — Uncertainty and When to Close the Well

### Approach

I used 0.125 m/s for the main estimate because it is halfway between
the two conductivity values in the handout. I then reran the model by manually setting the K value
at 0.05 and 0.20 m/s while keeping the boundary potentials, starting
position, and time step the same. This let me see how much the
arrival time changed due to conductivity alone.

### Results

| K (m/s) | Crossing (m east) | Arrival (days) | Arrival (years) |
|---:|---:|---:|---:|
| 0.05 | 7,581.61 | 10,316.79 | 28.3 |
| 0.125 | 7,582.08 | 4,127.01 | 11.3 |
| 0.20 | 7,582.56 | 2,579.56 | 7.1 |

The three runs reached the well within one meter of each other.
The low-conductivity run took about four times as long as the
high-conductivity run. I expected this because the highest K is four
times the lowest K, and changing K multiplies both flow components
by the same factor. The spill therefore follows nearly the same
route at different speeds.

My midpoint estimate is **11.3 years after release**, with a
**7.1–28.3 year range** from varying conductivity. For the town's
decision, I would plan to close the well **before about 7.1 years
after release** under the assumptions of this model, since that is
the earliest arrival I calculated. The range reflects uncertainty
in conductivity while holding the estimated boundaries and the
particle-speed assumption fixed. The calculation follows one
particle and does not estimate the dioxane concentration at the well.

