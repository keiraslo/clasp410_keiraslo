# 410 Lab 4: Snowball Earth
## Keira Slocum

## Overall Approach

I used a latitude-band model to test when Earth stays warm or freezes over. I added diffusion, spherical geometry, and radiation one at a time, then tuned diffusivity and emissivity to match the warm-Earth profile. With those values fixed, I turned on ice–albedo feedback and tested how starting temperatures and changes in sunlight affect the final climate.

### Task 1

#### How does the model reproduce the green curve in Figure 1 of the handout?

In Figure 1, basic diffusion flattens the warm-Earth profile to 3.13–4.86 °C. The spherical correction gives wider, warmer low-latitude bands more influence and raises the range to 11.72–12.23 °C. Radiation restores the latitude contrast, from 0.90 °C near the equator to −38.65 °C near the poles. All three curves follow the pattern in the handout.

#### Methodology

Each run used the warm-Earth start, 18 latitude bands, a 50 m mixed layer, and 10,000 one-year steps. Polar heat flux was zero, albedo was 0.3, and emissivity was 1.0. I used the radiation denominator in Equation 5 as written despite the volumetric units in Table 1.

#### Validation

Uniform temperature stayed constant with radiation off, and the spherical step satisfied the matrix equation. With diffusion off, temperatures matched analytical radiative equilibrium within 0.002 °C and held it for another step. All runs stayed finite and above absolute zero. Against the exact diffusion solution, errors fell from 0.000316 to 0.000158 to 0.000079 °C as the timestep halved from one year to half and then a quarter year.

#### Figure 1 · Adding the model terms

![Temperature by latitude for the initial warm Earth profile and the three versions of the model](Figure1.png)

### Task 2

#### Methodology

I varied diffusivity and emissivity in separate runs with albedo fixed at 0.3.

In Figure 2’s left panel, increasing diffusivity from 0 to 150 m²/s warms the southernmost band from −121 to −33 °C and cools the equator from about 7 to −1 °C. Diffusion moves heat toward the poles and flattens the profile. In the right panel, raising emissivity from 0.2 to 1.0 lowers the equator from 134 to 1 °C because the surface emits more infrared radiation. At zero emissivity, the global mean reached 416.2 °C after 10,000 years and was still rising.

#### Figure 2 · Diffusivity and emissivity sweeps

![Equilibrium temperature by latitude as diffusivity and emissivity vary independently](Figure2.png)

#### Findings and values for the rest of the lab

The best fit used 44 m²/s diffusivity and 0.72 emissivity, with an area-weighted error of 1.82 °C RMSE. In Figure 3, the fit peaks near 27 °C, about 1 °C above the reference. The larger mismatch is at the poles, where the fit ends near −32 °C south and −28 °C north versus about −42 °C in the reference. I used this pair in Tasks 3 and 4.

#### Figure 3 · Fit to the warm-Earth profile

![Reference warm Earth temperatures and the best-fit equilibrium profile by latitude](Figure3.png)

### Task 3

#### Methodology

I started the model from 60 °C, −60 °C, and the warm-Earth profile. I applied ice albedo everywhere for the first step of the warm-Earth run, then switched back to temperature-dependent albedo.

#### How do these results compare to each other?

The 60 °C hot start and the flash freeze overlap in Figure 4. Both peak near 27 °C, with only the three bands nearest each pole below the −10 °C ice threshold. Both end at 9.65 °C globally with 13.4% ice cover. One step at ice albedo was too short to cool the low latitudes below the threshold.

The −60 °C cold start is the dashed curve in Figure 4. Even its warmest bands reach only −13.4 °C, so ice covers 100% of Earth at a global mean of −24.97 °C.

#### What does it tell us about the stability of snowball vs. warm Earth solutions?

Both states persist under the same sunlight. In the cold run, bright ice keeps reflecting sunlight. In the warm runs, darker ice-free bands absorb more heat.

#### Figure 4 · Equilibria for the three starting conditions

![Equilibrium temperature by latitude for the hot start, cold start, and flash freeze with the ice threshold marked](Figure4.png)

### Task 4

#### Methodology

I stepped γ from 0.40 to 1.40 and back by 0.05, carrying each equilibrium into the next run.

#### Results

In Figure 5, thawing starts at γ = 1.10, where the mean jumps from −21.95 to 13.48 °C and ice cover drops to 23.4%. On the way down, ice cover is 50% at γ = 0.75 and reaches 100% at γ = 0.70.

#### Does the snowball Earth hypothesis represent an equilibrium solution that is stable?

Snowball Earth is stable in this model. At γ = 1.00 in Figure 5, the increasing branch is fully frozen at −24.97 °C, while the decreasing branch is 9.65 °C with 13.4% ice cover.

#### What does this plot tell you about the stability of the different equilibria?

The two branches at the same sunlight level show that which state persists depends on where the model started. The different thawing and refreezing thresholds show hysteresis.

#### Figure 5 · Global mean temperature on the way up and down

![Area-weighted global mean temperature versus solar multiplier for the increasing and decreasing sunlight runs](Figure5.png)

#### Given gamma's large range and the historical variation of S_0, do you think that Snowball Earth is a valid hypothesis?

Snowball Earth is plausible, but Figure 5 suggests the fainter Cryogenian Sun alone was insufficient to freeze the warm branch. The Sun was about 94% as bright as it is now, far above the refreezing point (γ = 0.70). At the nearby γ = 0.95, the cold branch is fully frozen at −28.11 °C, while the warm branch still has open water at 3.32 °C. A fainter Sun could sustain existing ice. The model leaves out changes in greenhouse gases, geography, and ice motion. [Cryogenian solar estimate](https://cp.copernicus.org/articles/22/845/2026/)


