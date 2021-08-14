import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import argparse


parser = argparse.ArgumentParser()
parser.add_argument("--name")
opts = parser.parse_args()

x = np.linspace(1, 5, 10)
y = np.linspace(20, 50, 10)

fig1 = plt.figure(1)
ax = fig1.add_subplot(211)
ax.plot(x, y)

print(opts.name)

fig1.savefig(str(opts.name) + '.png')
