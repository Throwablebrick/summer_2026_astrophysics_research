import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

stars = pd.read_csv("output.txt")
stars["l2"] = stars["lh"]*15 + stars["lm"]/60 + stars["ls"]/60
stars["b2"] = stars["bh"] + stars["bm"]/60 + stars["bs"]/60
plt.scatter(stars["l2"], stars["b2"])
plt.show()
