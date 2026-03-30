import numpy as np
import torch
from neural_network import *
import matplotlib.pyplot as plt
filename = r'sandbedheight-v1.dat'  # txt文件和当前脚本在同一目录下，所以不用写具体路径
pos = []
un_sand=np.ones([250,200])
j=0
unm=0
with open(filename, 'r') as file_to_read:
    while True:
        lines = file_to_read.readline() # 整行读取数据
        for line in lines.split():
            pos.append(line)
        for i in range(len(pos)):
            un_sand[j,i]=float(pos[i])/25
        pos=[]
        j+=1
        unm+=1
        if not lines:
            break

filename = r'slurryheight-v1.dat'  # txt文件和当前脚本在同一目录下，所以不用写具体路径
pos = []
un_slurry=np.ones([250,200])
j=0
unm=0
with open(filename, 'r') as file_to_read:
    while True:
        lines = file_to_read.readline() # 整行读取数据
        for line in lines.split():
            pos.append(line)
        for i in range(len(pos)):
            un_slurry[j,i]=float(pos[i])/25
        pos=[]
        j+=1
        unm+=1
        if not lines:
            break


fig = plt.figure()
#定义画布为1*1个划分，并在第1个位置上进行作图
ax = fig.add_subplot(111)
im = ax.imshow(un_slurry, cmap=plt.cm.rainbow)
#增加右侧的颜色刻度条
cbar=plt.colorbar(im)
plt.show()