'''
Review  the definition for Taylor series expansions.

Find the first four terms of the Maclaurin series (Taylor series expansions about 
(x=0) for the following expressions 

1) f(x) = e^x (sinx)
2) f(x) = (e^x)/1-x
3) f(x) = e^sinx
'''

# First four nonzero terms of each Maclaurin series:
# 1) e^x sin(x) = x + x^2 + x^3/3 - x^5/30 + ...
# 2) e^x/(1 - x) = 1 + 2x + 5x^2/2 + 8x^3/3 + ...
# 3) e^sin(x) = 1 + x + x^2/2 - x^4/8 + ...

import numpy as np

#We can create a list of all of out coefficients going up to five terms (for 2!, 3!, 4!, 5!)
# (shouldnt really need more than that since we're approximating)
exp_x = np.array([1, 1, 1/2, 1/6, 1/24, 1/120])
sin_x = np.array([0, 1, 0, -1/6, 0, 1/120])

#creating empty list
exp_sin = np.zeros(5)
exp_sin[0] = 1
#We can write a for loop in which we calculate the exponent of the e to the sine term
# for the index k going from 1-n
# example : k=1 -> base term is sin_x[1](x) and the step term is exp_sin[2](x^2)
# then for 2 we combine it the other way
# then for 3, we multiple the third degree by the starting constant

for n in range(1, 5):
	exp_sin[n] = sum(k * sin_x[k] * exp_sin[n-k] for k in range(1, n+1)) / n


# We want to find the product of two infinite series
#I googled it and it said you can use np.convolve to get the cauchy product(?)
# I also had to google what that meant
series = [
	np.convolve(exp_x, sin_x)[:6],
	#starting with an array of ones, sum the elements that overlap ^x for each array element
	np.convolve(exp_x, np.ones(6))[:4],
	exp_sin,
]
for number, coefficients in enumerate(series, start=1):
	print(f"{number}) coefficients by power of x:", coefficients)

