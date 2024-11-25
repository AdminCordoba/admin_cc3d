# Figuras en un plano
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from os import listdir
from os.path import join, dirname, isfile

figures_dir = "/home/admincordoba/Documents/Adhesividad/Figures/muestra1/"
sections_dir = "/home/admincordoba/Documents/Adhesividad/Figures/muestra1-secciones/"

figs = [f for f in listdir(figures_dir) if isfile(join(figures_dir, f))]
print(len(figs))

tp = "types.png"
typesfigs = [i for i in figs if tp in i.split("-")]
for j in range(len(typesfigs)):
   typesfigs[j] = typesfigs[j].replace("-types.png", "")
print(len(typesfigs))
print(typesfigs)

sortedfigs = sorted(typesfigs, key=lambda x: tuple(map(float, x.split("_"))))
print(sortedfigs)

sections = {}
for i in range(0, 110, 10):
  sctn = "_" + str(float(i)) + "_"
  print(sctn)
  sections["ab%s" % i] = [k for k in sortedfigs if sctn in k]
print(sections)

fig,axs = plt.subplots(11,11)
ij_indeces = [(i,j) for i in range(11) for j in range(11)]
for m in sections:
    for ij,f in zip( ij_indeces, sections[m]):
        i,j = ij
        filename = f + "-types.png"
        filename = join(dirname(figures_dir), filename)
        print(filename)
        f = mpimg.imread(filename)
        axs[i,j].imshow(f)
        axs[i,j].set_xticks([])
        axs[i,j].set_yticks([])
    sect_filename = m + ".png"
    sect_filename = join(dirname(sections_dir), sect_filename)
    print(sect_filename)
    plt.savefig(sect_filename)
