#######################################################
# Adhesive energies for multiple alleles per celltype #
#######################################################
from string import digits
import itertools
from gamma import random_values_array

cell_types = ["a", "b"]

# 2 alleles per cell type
num_alleles = list(digits[1:3])

alleles = []
for t in cell_types:
    for n in num_alleles:
        alleles.append(t + n)
print(alleles)

js = ["".join(a) for a in itertools.combinations_with_replacement(alleles, r=2)]
js = [item for item in js]
print(len(js))
print(js)

