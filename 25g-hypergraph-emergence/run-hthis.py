import numpy as np
from pathlib import Path

# ---------------------------------------------------------------
# Settings: edit these to match your setup
# ---------------------------------------------------------------
from this import this_hierarchical   # 1. load the function

INPUT_FILES = ["X-temp.csv", "dX-temp.csv", "lambda-temp.csv", "k_screen-temp.csv"] 
OUTPUT_FILES = ["ainf2-temp.csv", "ainf3-temp.csv"]


# ---------------------------------------------------------------
# 2. Read the inputs from CSV files
#    (header-less numeric CSVs; a single value is passed as a scalar,
#     anything larger is passed as a numpy array)
# ---------------------------------------------------------------
def read_input(path):
    data = np.loadtxt(path, delimiter=",")
    return data.item() if data.size == 1 else data


X, dX, lam, k_screen = (read_input(p) for p in INPUT_FILES)
X = X.T
dX = dX.T

# ---------------------------------------------------------------
# 3. Run the function
# ---------------------------------------------------------------
scores, info = this_hierarchical(X, dX, lam=lam, k_screen=k_screen)

ainf20 = np.array(scores["pair"])
n = len(ainf20[0,:])
ainf2 = np.zeros((0,3))
a = []
for i in range(n):
    for j in range(n):
        if i != j:
            a.append(np.array([i+1, j+1, ainf20[i,j]]))
if len(a) > 0:
    ainf2 = np.vstack(a)
else:
    ainf2 = []

temp = [list(key) + [value] for key, value in scores["tri"].items()]
if len(temp) > 0:
    ainf3 = np.vstack(temp)
else:
    ainf3 = []

# ---------------------------------------------------------------
# 4. Write the outputs to CSV files
# ---------------------------------------------------------------
def write_output(value, path):
    # atleast_2d turns scalars and 1-D arrays into a 2-D table
    np.savetxt(path, np.atleast_2d(value), delimiter=",")


for value, path in zip((ainf2, ainf3), OUTPUT_FILES):
    write_output(value, path)

print("Done. Wrote:", ", ".join(OUTPUT_FILES))
