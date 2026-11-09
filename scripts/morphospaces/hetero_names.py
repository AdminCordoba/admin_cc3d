#######################################################
# Adhesive energies for multiple alleles per celltype #
#######################################################
from string import digits
import itertools

# Set cell_types names
cell_types = ["a", "b"]

# Set number of alleles per cell_type, in this case 2
num_alleles = list(digits[1:3])

# Get list with all alleles within the population
alleles = []
for t in cell_types:
    for n in num_alleles:
        alleles.append(t + n)
# print(alleles)

# Get list of all possible interactions within the population
js = ["".join(a) for a in itertools.combinations_with_replacement(alleles, r=2)]
js = [item for item in js]
# print(len(js))
# print(js)

# Sort list of interactions
def sort_key(s):
    # split string into letter-number pairs
    l1, n1, l2, n2 = s[0], int(s[1]), s[2], int(s[3])
    
    # merge allele letters (so ab == ba)
    letters = ''.join(sorted([l1, l2]))
    
    # sort the numeric parts as a tuple (so 1,2 == 2,1)
    numbers = tuple(sorted([n1, n2]))
    
    return (letters, numbers)

sorted_js = sorted(js, key=sort_key)
print(sorted_js)
# print(type(sorted_js))
