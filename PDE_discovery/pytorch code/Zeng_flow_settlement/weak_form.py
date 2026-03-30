# -*- coding: utf-8 -*-
"""
Created on Thu Aug 20 10:43:52 2020

@author: Xu Hao
"""

import numpy as np
import torch
import random
from torch.nn import Linear, Tanh, Sequential
from torch.autograd import Variable
import torch.nn as nn
import os
import torch.nn.functional as F
from neural_network import ANN, PINNLossFunc, random_data,ANN_sin
import matplotlib.pyplot as plt

try:
    os.makedirs('F/')
    os.makedirs('U/')
except OSError:
    pass

def fun(Gauss_x,t):
    C_inlet=1
    C_max=2.5
    database=torch.zeros([5,2])
    for i in range(5):
        database[i,0]=Gauss_x[i]
        database[i,1]=t
    database = Variable(database, requires_grad=True)
    PINNstatic=Net(database)
    H_slurry_grad = torch.autograd.grad(outputs=PINNstatic[:,1].sum(), inputs=database, create_graph=True)[0]
    Ht_slurry = H_slurry_grad[:, 1]
    Ht_slurry_n = Ht_slurry.data.numpy()
    H_sand_grad = torch.autograd.grad(outputs=PINNstatic[:, 0].sum(), inputs=database, create_graph=True)[0]
    Ht_sand = H_sand_grad[:, 1]
    Ht_sand_n = Ht_sand.data.numpy()
    Left=C_inlet*(Ht_slurry_n-Ht_sand_n)+C_max*Ht_sand_n
    return Left

def gauss_legenre(a,b,t):
    GauFive={0.9061798459:0.2369268851,0.5384693101:0.4786286705,0:0.5688888889}
    GauSum = 0.0
    Gauss_x=np.zeros([5])
    Gauss_x[0]=((b - a) *0.9061798459 + a + b) / 2
    Gauss_x[1]=((b - a) *0.5384693101 + a + b) / 2
    Gauss_x[2]=((b - a) *0 + a + b) / 2
    Gauss_x[3]=((a-b) *0.9061798459 + a + b) / 2
    Gauss_x[4]=((a - b) * 0.5384693101 + a + b) / 2
    Fun=fun(Gauss_x,t)
    GauSum+=Fun[0]*0.2369268851
    GauSum+=Fun[1]*0.4786286705
    GauSum+=Fun[2]*0.5688888889
    GauSum+=Fun[3]*0.2369268851
    GauSum+=Fun[4]*0.4786286705
    GauSum = GauSum * (b - a) / 2
    return GauSum

if torch.cuda.is_available():
    DEVICE = torch.device('cuda')
    torch.backends.cudnn.benchmark = True
else:
    DEVICE = torch.device('cpu')

seed_n = 525
max_tol = 10
min_tol = 0.001
iter_num = 10000000
choose_PINN = 100000
validate_PINN = 10000
noise_level = 0
Net = ANN(in_neuron=2, hidden_neuron=50, out_neuron=2)
Net.load_state_dict(torch.load('model_save_entire/draft-360000-0-softplus/draft-10000-50000.pkl'))
x_shape=nx=300
t_shape=nt=600
total=x_shape*t_shape
# x = np.linspace(0, 20, x_shape)
# t = np.linspace(500, 1490, t_shape)
xcoeff = 1/25
tcoeff = 5.888e-3 # for case I
#tcoeff = 3.310149e-3# for case II
x = np.linspace(10*xcoeff, 390*xcoeff, x_shape)
t = np.linspace(100*tcoeff, 3900*tcoeff, t_shape)
dx=x[1]-x[0]
length=dx
data=torch.zeros(2)
h_data=torch.zeros([total,1])
database=torch.zeros([total,2])
num=0
for j in range(nx):
    for i in range(nt):
        data[0]=x[j]
        data[1]=t[i]
        database[num]=data
        num+=1

database = Variable(database, requires_grad=True)
PINNstatic=Net(database).reshape(total,2)


#u_t=np.load('F/F-quan.npy').reshape(total,1)


H_grad_sand = torch.autograd.grad(outputs=PINNstatic[:,0].sum(), inputs=database, create_graph=True)[0]
H_grad_slurry=torch.autograd.grad(outputs=PINNstatic[:,1].sum(), inputs=database, create_graph=True)[0]


Hx_sand=H_grad_sand[:,0].reshape(total,1)
Hx_slurry=H_grad_slurry[:,0].reshape(total,1)
Hx_sand_n=Hx_sand.data.numpy().reshape(nx,nt).T
Hx_slurry_n=Hx_slurry.data.numpy().reshape(nx,nt).T

Hxx_sand=torch.autograd.grad(outputs=Hx_sand.sum(), inputs=database,create_graph=True)[0][:,0].reshape(total,1)
Hxx_slurry=torch.autograd.grad(outputs=Hx_slurry.sum(), inputs=database,create_graph=True)[0][:,0].reshape(total,1)
Hxx_sand_n=Hxx_sand.data.numpy().reshape(nx,nt).T
Hxx_slurry_n=Hx_slurry.data.numpy().reshape(nx,nt).T

Hxxx_sand=torch.autograd.grad(outputs=Hxx_sand.sum(), inputs=database,create_graph=True)[0][:,0].reshape(total,1)
Hxxx_slurry=torch.autograd.grad(outputs=Hxx_slurry.sum(), inputs=database,create_graph=True)[0][:,0].reshape(total,1)
Hxxx_sand_n=Hxxx_sand.data.numpy().reshape(nx,nt).T
Hxxx_slurry_n=Hxxx_slurry.data.numpy().reshape(nx,nt).T


H_sand_n=PINNstatic[:,0].data.numpy().reshape(nx,nt).T
H_slurry_n=PINNstatic[:,1].data.numpy().reshape(nx,nt).T
Ht_sand=H_grad_sand[:,1].reshape(total,1)
Ht_sand_n=Ht_sand.data.numpy().reshape(nx,nt).T
Ht_slurry=H_grad_slurry[:,1].reshape(total,1)
Ht_slurry_n=Ht_slurry.data.numpy().reshape(nx,nt).T
F_theory1 = (PINNstatic[:,1]-PINNstatic[:,0])*(1-PINNstatic[:,1])/(1-PINNstatic[:,0])*H_grad_slurry[:,0]
F_theory1_n = F_theory1.data.numpy().reshape(nx,nt).T
F_theory2 = (PINNstatic[:,1]-PINNstatic[:,0])/(1-PINNstatic[:,0])*0.1/0.1472
F_theory2_n = F_theory2.data.numpy().reshape(nx,nt).T
np.savetxt("h.txt",Ht_slurry_n.T,delimiter=' ')

#fig = plt.figure()
#定义画布为1*1个划分，并在第1个位置上进行作图
#ax = fig.add_subplot(111)
#im = ax.imshow(Ht_sand_n, cmap=plt.cm.rainbow)
#增加右侧的颜色刻度条
#cbar=plt.colorbar(im)
#plt.show()

Inter_H_t=np.zeros([t_shape,x_shape])
F=np.zeros([t_shape,x_shape])


#从左往右积分
# F[:,0]=0
# for i in range(t_shape):
#     for j in range(x_shape-1):
#         Inter_H_t[i,j]=gauss_legenre(x[j],x[j]+length,t[i])
#         if j==0:
#             F[i,j+1]=Inter_H_t[i,j]
#         if j!=0:
#             F[i,j+1]=F[i,j]+Inter_H_t[i,j]
#     print(i)


#从右往左积分
F[:,x_shape-1]=0
for i in range(t_shape):
    for j in range(x_shape-1):
        Inter_H_t[i,x_shape-1-j]=gauss_legenre(x[x_shape-1-j]-length,x[x_shape-1-j],t[i])
        if j==0:
            F[i,x_shape-j-2]=Inter_H_t[i,x_shape-1-j]
        if j!=0:
            F[i,x_shape-j-2]=F[i,x_shape-j-1]+Inter_H_t[i,x_shape-j-1]
    print(i)
F = F
np.save('F/F-quan',F)
np.save("U/U-quan_slurry",H_slurry_n)
np.save("U/U-quan_sand",H_sand_n)
np.save("U/Hx_n-quan_sand",Hx_sand_n)
np.save("U/Hx_n-quan_slurry",Hx_slurry_n)
np.save("U/Hxx_n-quan_sand",Hxx_sand_n)
np.save("U/Hxx_n-quan_slurry",Hxx_slurry_n)
np.save("F/F_theory1_n.npy",F_theory1_n)
np.save("F/F_theory2_n.npy",F_theory2_n)



np.savetxt("py-hs.txt",H_slurry_n.T,delimiter=' ')
np.savetxt("py-hb.txt",H_sand_n.T,delimiter=' ')
np.savetxt("py-hsx.txt",Hx_slurry_n.T,delimiter=' ')
np.savetxt("py-hbx.txt",Hx_sand_n.T,delimiter=' ')
np.savetxt("py-f1.txt",F_theory1_n.T,delimiter=' ')
np.savetxt("py-f2.txt",F_theory2_n.T,delimiter=' ')
np.savetxt("py-f.txt",F.T,delimiter=' ')



fig = plt.figure()
#定义画布为1*1个划分，并在第1个位置上进行作图
ax = fig.add_subplot(111)
im = ax.imshow(H_sand_n, cmap=plt.cm.rainbow)
#增加右侧的颜色刻度条
cbar=plt.colorbar(im)
plt.show()