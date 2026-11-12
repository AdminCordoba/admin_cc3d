# Figuras en un plano
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from os import listdir, rename
from os.path import join, dirname, isfile

figures_dir = "/home/admincordoba/Documents/Adhesividad/Figures/muestra1-2/"
sections_dir = "/home/admincordoba/Documents/Adhesividad/Figures/muestra1-2_secciones/"

figs = [f for f in listdir(figures_dir) if isfile(join(figures_dir, f))]
print(len(figs))

tp = "types.png"
typesfigs = [i for i in figs if tp in i.split("-")]
print(typesfigs)
print(len(typesfigs))



for j in range(len(typesfigs)):
   typesfigs[j] = typesfigs[j].replace("-types.png", "")

typesfigs2 = []
for p in typesfigs:
   p = tuple(map(float, p.split("_")))
   p = tuple(map(str, p))
   p = "_".join(p)
   typesfigs2.append(p)
print(typesfigs2)
print(len(typesfigs))
print(len(typesfigs2))

typesfigs3 = []
for p in typesfigs2:
   newname = p + "-types.png"
   typesfigs3.append(newname)
print(typesfigs3)

for figname in listdir(figures_dir):
   if figname in typesfigs:
      rename()



'''
for f in listdir(figures_dir) if isfile(join(figures_dir, f))

i = 0
for filename in os.listdir(path):
    os.rename(os.path.join(path,filename), os.path.join(path,'captured'+str(i)+'.jpg'))
    i = i +1
old_file = os.path.join("directory", "a.txt")
new_file = os.path.join("directory", "b.kml")
os.rename(old_file, new_file)

sortedfigs = sorted(typesfigs, key=lambda x: tuple(map(float, x.split("_"))))
print(sortedfigs)

sections = {}
for i in range(0, 105, 5):
  sctn = "_" + str(float(i)) + "_"
  print(sctn)
  sections["ab%s" % i] = [k for k in sortedfigs2 if sctn in k]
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
'''