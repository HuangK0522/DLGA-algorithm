import numpy as np
import random
import heapq
import matplotlib.pyplot as plt
F_theory1_n=np.load("F/F_theory1_n.npy")
F_theory2_n=np.load("F/F_theory2_n.npy")
F=np.load("F/F-quan.npy")
u=np.load("U/U-quan_slurry.npy")
min_val = 0.01
max_val = 0.99
coef=np.zeros([600])
x_shape=nx=300
t_shape=nt=600
total=x_shape*t_shape
# x = np.linspace(0, 20, x_shape)
# t = np.linspace(500, 1490, t_shape)
xcoeff = 1/25
tcoeff = 5.888e-3 # for case I
#tcoeff = 3.310149e-3# for case II
x = np.linspace(10*xcoeff, 390*xcoeff, x_shape)
t = np.linspace(200*tcoeff, 4000*tcoeff, t_shape)
print(F_theory1_n)
for i in range(600):
    left_1=F_theory1_n[i].reshape(300,1)
    left_2 = F_theory2_n[i].reshape(300, 1)
    #left_1 = -left_1 + left_2
    right=F[i].reshape(300,1)-1*left_2
    #right = F[i].reshape(300, 1)
    u_value=u[i].reshape(300,1)
    #left = -left_1 + left_2
    left = left_1#np.hstack((left_1,left_2))
    recover_num=np.where((u_value<max_val)&(u_value>min_val))[0]
    left_delete=left[recover_num]
    right_delete=right[recover_num]
    # plt.plot(left)
    # plt.plot(right,c='red')
    # plt.show()

    x=np.linalg.lstsq(left_delete,right_delete)[0]
    coef[i]=np.array(x)[0]

plt.plot(coef)
plt.show()

# t=np.linspace(-200*tcoeff, 2400*tcoeff, t_shape)
# plt.plot(-0.2113*t*np.exp(-0.241*t)-0.2326)
# plt.show()




# max_iter=5
# partial_prob=0.5
# genes_prob=0.7
# cross_rate=0.8
# mutate_rate=0.2
# coeffic_mutate_rate=0.6
# pop_size=1000
# n_generations=200
# delta = 0.001
# d_up=10000
# d_low=-10000
# boom_rate=0.8
#
#
# def random_module():
#     genes_module=[]
#     for i in range(max_iter):
#         a=random.randint(0,4)
#         genes_module.append(a)
#         prob=random.uniform(0,1)
#         if prob>partial_prob:
#             break
#     return genes_module
#
# def random_gene():
#     genes=[]
#     for i in range(max_iter):
#         gene_random=random_module()
#         if sorted(gene_random) not in genes:
#             genes.append(sorted(gene_random))
#         prob=random.uniform(0,1)
#         if prob>genes_prob:
#             break
#     return genes
#
# def coefficient(gene):
#     coeffic=[]
#     for gene_module in gene:
#         coef_module = []
#         for i in range(len(gene_module)):
#             n=random.randint(d_low,d_up)
#             coef_module.append(n*delta)
#         coeffic.append(coef_module)
#     return coeffic
#
# def translate_DNA(gene,u,coeffic):
#     gene_translate=np.ones([u.shape[0],u.shape[1]])
#     #print(gene,coeffic)
#     for j in range(len(gene)):
#         gene_module=gene[j]
#         coe=coeffic[j]
#         #print(gene_module,coe)
#         module_out=np.ones([u.shape[0],u.shape[1]])
#         for i in range(len(gene_module)):
#             #print(coe[i])
#             temp = np.ones([u.shape[0], u.shape[1]])
#             if coe[i]!=0:
#                 if gene_module[i]==0:
#                     temp=np.ones([u.shape[0],u.shape[1]])
#                 if gene_module[i]==1:
#                     temp=u*coe[i]
#                 if gene_module[i]==2:
#                     temp=np.sin(u*coe[i])
#                 if gene_module[i]==3:
#                     temp=np.cos(u*coe[i])
#                 if gene_module[i]==4:
#                     temp=np.exp(u*coe[i])
#             if coe[i]==0:
#                 if gene_module[i]==0:
#                     temp=np.zeros([u.shape[0],u.shape[1]])
#                 if gene_module[i]==1:
#                     temp=np.zeros([u.shape[0],u.shape[1]])
#                 if gene_module[i]==2:
#                     temp=np.zeros([u.shape[0],u.shape[1]])
#                 if gene_module[i]==3:
#                     temp=np.ones([u.shape[0],u.shape[1]])
#                 if gene_module[i]==4:
#                     temp=np.ones([u.shape[0],u.shape[1]])
#             #print(gene_module)
#             module_out*=temp
#         gene_translate=np.hstack((gene_translate,module_out))
#     gene_translate=np.delete(gene_translate,[0],axis=1)
#     return gene_translate
#
# def get_fitness(gene_translate,u_t,genome):
#     lst=np.linalg.lstsq(gene_translate,u_t,rcond=None)
#     l_coef=0
#     coef=lst[0]
#     res=u_t
#     for i in range(coef.shape[0]):
#         res=res-coef[i,0]*(gene_translate[:,i].reshape(u_t.shape[0],1))
#     for i in range(len(genome)):
#         temp=genome[i]
#         for j in range(len(temp)):
#             if temp[j]!=0:
#                 l_coef=1
#     MSE=np.sum(res**2)/400+0.0001*coef.shape[0]#+0.0001*l_coef
#     return coef,MSE
#
# def cross_over(gene,father,father_coeffic,coeffic):
#     cross_prob=random.uniform(0,1)
#     child=father.copy()
#     child_coeffic=father_coeffic.copy()
#     total_gene=gene.copy()
#     total_coeffic=coeffic.copy()
#     if cross_prob<cross_rate:
#         mother_index=random.randint(0,len(gene)-1)
#         mother=total_gene[mother_index]
#         mother_coeffic=total_coeffic[mother_index]
#         swap_index_mother = random.randint(0, len(mother)-1)
#         swap_index_father= random.randint(0, len(father)-1)
#         swap_mother=mother[swap_index_mother]
#         swap_mother_coeffic=mother_coeffic[swap_index_mother]
#         child[swap_index_father]=swap_mother
#         child_coeffic[swap_index_father]=swap_mother_coeffic
#     return child,child_coeffic
#
# def mutate(total_child,total_child_coeffic):
#     new_child=total_child.copy()
#     new_child_coeffic=total_child_coeffic.copy()
#     for i in range(len(total_child)):
#         mutate_prob = random.uniform(0, 1)
#         child=total_child[i].copy()
#         child_coeffic=total_child_coeffic[i].copy()
#         if mutate_prob < mutate_rate:
#             child_index=random.randint(0,len(child)-1)
#             mutate_select=child[child_index]
#             gene_index=random.randint(0,len(mutate_select)-1)
#             gene_select=mutate_select[gene_index]
#             if gene_select==4:
#                 new_gene=3
#             if gene_select==3:
#                 new_gene=2
#             if gene_select==2:
#                 new_gene=1
#             if gene_select == 1:
#                 new_gene = 0
#             if gene_select == 0:
#                 new_gene = 4
#             child[child_index][gene_index]=new_gene
#             new_child[i]=child
#             # child_coeffic[child_index][gene_index] = np.random.randint(-1000, 1000) * delta
#             # new_child_coeffic[i] = child_coeffic
#
#         child_dele=new_child[i].copy()
#         child_dele_coeffic=new_child_coeffic[i].copy()
#         if len(child_dele) > 1:
#             dele_prob = random.uniform(0, 1)
#             if dele_prob<mutate_rate:
#                 delete_index = random.randint(0, len(child_dele) - 1)
#                 child_dele.pop(delete_index)
#                 child_dele_coeffic.pop(delete_index)
#                 new_child[i]=child_dele
#                 new_child_coeffic[i]=child_dele_coeffic
#         add_prob = random.uniform(0, 1)
#         if add_prob<mutate_rate:
#             add_gene=random_module()
#             new_child[i].append(add_gene)
#             coef_module = []
#             for k in range(len(add_gene)):
#                 n = random.randint(d_low, d_up)
#                 coef_module.append(n * delta)
#             add_gene_coeffic=coef_module
#             new_child_coeffic[i].append(add_gene_coeffic)
#
#         mutate_prob = random.uniform(0, 1)
#         if mutate_prob < coeffic_mutate_rate:
#             child_coeffic_index = random.randint(0, len(new_child[i]) - 1)
#             mutate_coeffic_select = new_child[i][child_coeffic_index]
#             gene_coeffic_index = random.randint(0, len(mutate_coeffic_select) - 1)
#             new_child_coeffic[i][child_coeffic_index][gene_coeffic_index] = np.random.randint(d_low, d_up) * delta
#
#
#     return new_child,new_child_coeffic
#
# def select(total_child,total_child_coeffic):    # nature selection wrt pop's fitness
#     fitness_list=[]
#     new_child=[]
#     new_child_coeffic=[]
#     num=0
#     for child in total_child:
#         child_translate=translate_DNA(child,u,total_child_coeffic[num])
#         coef, MSE = get_fitness(child_translate, u_t,child)
#         fitness_list.append(MSE)
#         num+=1
#     #print(fitness_list)
#     re1 = list(map(fitness_list.index, heapq.nsmallest(pop_size, fitness_list)))
#     #print(re1)
#     re2 = heapq.nsmallest(pop_size, fitness_list)
#     for index in re1:
#         new_child.append(total_child[index])
#         new_child_coeffic.append(total_child_coeffic[index])
#     #print(new_child)
#     return new_child,new_child_coeffic
#
#
#
# nt=600
# u=t.reshape([600,1])
# u_t=coef.reshape([600,1])
# #
# # gene =[[0]]
# # gene_translate = translate_DNA(gene, u)
# # coef, MSE = get_fitness(gene_translate, u_t)
# # print(coef,MSE)
# #
# # gene =[[0, 2], [0, 0, 0, 0]]
# # gene_translate = translate_DNA(gene, u)
# # coef, MSE = get_fitness(gene_translate, u_t)
# # print(coef,MSE)
# # u_t=np.array([[3],[8],[103.1],[13],[42.9],[13]])
# # u=np.array([[2],[3],[4],[7],[9],[11]])
# # u_x=np.array([[1],[5],[99],[6],[34],[2]])
# # u_xx=np.array([[23],[43],[42],[71],[19],[16]])
# total_MSE=[]
# total_genes=[]
# total_coeffic=[]
# for i in range(pop_size):
#     gene=random_gene()
#     coeffic=coefficient(gene)
#     gene_translate=translate_DNA(gene,u,coeffic)
#     coef,MSE=get_fitness(gene_translate,u_t,gene)
#     total_genes.append(gene)
#     total_coeffic.append(coeffic)
#     total_MSE.append(MSE)
# print(sum(total_MSE)/50)
# #print(total_genes)
# #print(total_MSE)
# child_select,child_select_coeffic=select(total_genes,total_coeffic)
# #print(child_select,child_select_coeffic)
# print("-----------------------------")
# print("The best one: ", child_select[0], "coeffic:", child_select_coeffic[0])
# gene = child_select[0]
# coeff = child_select_coeffic[0]
# gene_translate = translate_DNA(gene, u, coeff)
# coef, MSE = get_fitness(gene_translate, u_t,gene)
# print("The best coef:", coef)
# print('The best MSE', MSE)
#
#
# total_child=[]
# total_child_coeffic=[]
# num=0
# for father in total_genes:
#     father_coeffic=total_coeffic[num]
#     child,child_coeffic=cross_over(total_genes,father,father_coeffic,total_coeffic)
#     total_child.append(child)
#     total_child_coeffic.append(child_coeffic)
#     num+=1
#
#
# #print(total_genes,total_coeffic)
# num=0
# for father in total_genes:
#     father_coeffic=total_coeffic[num]
#     child,child_coeffic=cross_over(total_genes,father,father_coeffic,total_coeffic)
#     total_child.append(child)
#     total_child_coeffic.append(child_coeffic)
#     num+=1
#
#
# # for i in range(200):
# #     print(total_child[i],total_child_coeffic[i],i)
# # print('-------------------------------------------------------------------------------')
# mutate(total_child,total_child_coeffic)
# # for i in range(200):
# #     print(total_child[i],total_child_coeffic[i],i)
# # print('-------------------------------------------------------------------------------')
#
#
# total_child_de=[]
# total_coeffic_de=[]
# for j in range(len(total_child)):
#     child=total_child[j]
#     c_coeffic=total_child_coeffic[j]
#     new_child=[]
#     new_child_coeffic=[]
#     new_sort_child=[]
#     #print(len(child),len(total_child_coeffic[num_child]))
#     #print(child,c_coeffic,j)
#     for i in range(len(child)):
#         item=child[i]
#         item_coeffic=c_coeffic[i]
#         #print(item,item_coeffic)
#         if sorted(item) not in new_sort_child:
#             new_sort_child.append(sorted(item))
#             new_child.append(item)
#             new_child_coeffic.append(item_coeffic)
#     total_child_de.append(new_child)
#     total_coeffic_de.append(new_child_coeffic)
#
#
#
#
# child_select,child_select_coeffic=select(total_child_de,total_coeffic_de)
# #print(child_select,child_select_coeffic)
# print("-----------------------------")
# print("The best one: ", child_select[0], "coeffic:", child_select_coeffic[0])
# gene = child_select[0]
# coeff = child_select_coeffic[0]
# gene_translate = translate_DNA(gene, u, coeff)
# coef, MSE = get_fitness(gene_translate, u_t,gene)
# print("The best coef:", coef)
# print('The best MSE', MSE)
#
# for iter in range(n_generations):
#     total_child = []
#     total_child_coeffic=[]
#     best=child_select[0].copy()
#     best_coeffic=child_select_coeffic[0].copy()
#     best_save=np.array(best)
#     best_coeffic_save=np.array(best_coeffic)
#     np.save("best_save",best_save)
#     np.save("best_coeffic_save",best_coeffic_save)
#     child_loser=child_select.copy()
#     child_coeffic_loser=child_select_coeffic.copy()
#     child_loser.pop(0)
#     child_coeffic_loser.pop(0)
#     boom=np.random.uniform(-1,1)
#     if boom<boom_rate:
#         boom_coeffic = []
#         for m in range(len(child_coeffic_loser)):
#             boom_loser=child_coeffic_loser[m].copy()
#             new_boom=[]
#             for n in range(len(boom_loser)):
#                 boom_gene=boom_loser[n].copy()
#                 boom_small=[]
#                 for gene in boom_gene:
#                     a=random.randint(d_low,d_up)*delta
#                     boom_small.append(a)
#                 new_boom.append(boom_small)
#             boom_coeffic.append(new_boom)
#
#         child_coeffic_loser=boom_coeffic.copy()
#     # print(total_genes,total_coeffic)
#     num = 0
#     for father in child_loser:
#         father_coeffic = child_coeffic_loser[num]
#         child, child_coeffic = cross_over(child_loser, father, father_coeffic, child_coeffic_loser)
#         total_child.append(child)
#         total_child_coeffic.append(child_coeffic)
#         num += 1
#     num = 0
#     for father in child_loser:
#         father_coeffic = child_coeffic_loser[num]
#         child, child_coeffic = cross_over(child_loser, father, father_coeffic, child_coeffic_loser)
#         total_child.append(child)
#         total_child_coeffic.append(child_coeffic)
#         num += 1
#
#     # for i in range(30):
#     #     print(total_child[i],total_child_coeffic[i],i)
#     #     print('-------------------------------------------------------------------------------')
#     mutate(total_child,total_child_coeffic)
#     # for i in range(30):
#     #     print(total_child[i],total_child_coeffic[i],i)
#     #     print('-------------------------------------------------------------------------------')
#     best_load=np.load("best_save.npy",allow_pickle=True)
#     best_coeffic_load=np.load("best_coeffic_save.npy",allow_pickle=True)
#     best=best_load.tolist()
#     best_coeffic=best_coeffic_load.tolist()
#     total_child.insert(0,best)
#     total_child_coeffic.insert(0,best_coeffic)
#     total_child_de = []
#     total_coeffic_de = []
#     for j in range(len(total_child)):
#         child = total_child[j]
#         c_coeffic = total_child_coeffic[j]
#         new_child = []
#         new_child_coeffic = []
#         new_sort_child = []
#         # print(len(child),len(total_child_coeffic[num_child]))
#         for i in range(len(child)):
#             item = child[i]
#             item_coeffic = c_coeffic[i]
#             # print(item,item_coeffic)
#             if sorted(item) not in new_sort_child:
#                 new_sort_child.append(sorted(item))
#                 new_child.append(item)
#                 new_child_coeffic.append(item_coeffic)
#         total_child_de.append(new_child)
#         total_coeffic_de.append(new_child_coeffic)
#     child_select,child_select_coeffic = select(total_child_de,total_coeffic_de)
#     print("-----------------------------")
#     print("The best one: ",child_select[0],"coeffic:",child_select_coeffic[0])
#     gene=child_select[0]
#     coeff=child_select_coeffic[0]
#     gene_translate=translate_DNA(gene,u,coeff)
#     coef,MSE=get_fitness(gene_translate,u_t,gene)
#     print("The best coef:",coef)
#     print('The best MSE',MSE)
