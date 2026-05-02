#Code for example 1 from section 5.1

#Import Packages
using LinearAlgebra
using CSV, DelimitedFiles
using KNITRO
using JuMP, NEOSServer

#Solver and NEOS settings
model = Model() do
    return NEOSServer.Optimizer(; email = "jacksongernesto@hotmail.com", solver = "Knitro") #Use your email address
    # return NEOSServer.Optimizer(; email = "your_email@domain", solver = "Knitro") #Use your email address
end
set_optimizer_attribute(model, "ms_enable", 1);                                   #Enable multistart 
set_optimizer_attribute(model, "ms_maxsolves", 1000);                             #Number of initial conditions to test


#Parameters

#System as in eq (1)-(2)
A = [0.7 0.7; -0.7 0.7];
B = [];
Bp =[1;1];
C = [1 1];
Du = [];
Dn = [];

#Sets
E = [1/6 0; 0 1/6];           #as in (12)
N = [];                   #as in (5)
P = [1];                  #as in (4)

X0 = [1 0; 0 1];          #as in (30)
S = I(2);                 #as in (25)

nx = 2; # Number of states (x)
nu = 0; # Number of inputs  (u)
ny = 1; # Number of outputs (y)
le = 2; # Number of state constraints (X)
nn = 0; # Number of output disturbances (\eta)
ln = 0; # Number of rows of N
np = 1; # Number of state disturbances (p)
lp = 1; # Number of rows of P

ls = 2; # Number of rows of S
lx0 = 2;# Number of rows of X0


lg = 3; #Maximum number os faces/complexity of set G (rows of G)

#Variables and their bounds
@variable(model, -100 <= G[1:lg,1:nx] <= 100)
@variable(model, -1 <= H[1:lg,1:lg] <= 1)
@variable(model, -1 <= F1[1:lg,1:lp] <= 1)
@variable(model, -1 <= F2[1:lg,1:ln] <= 1)
@variable(model, -10 <= U0[1:lg,1:lx0] <= 10)
@variable(model, -100 <= T[1:lg,1:ls] <= 100)
@variable(model, -10 <= U[1:le,1:lg] <= 10)
@variable(model, -100 <= L[1:nx,1:ny] <= 100)
@variable(model, -1000 <= V[1:nx,1:lg] <= 1000)
@variable(model, 0 <= rho[1:lg] <= 1)
@variable(model, 0 <= lambda <= 0.9999)
@variable(model, 0 <= sigma[1:ls])

vartheta = 0.9; #weighting factor 

#Objective Function
@objective(model, Min, vartheta*(sum(rho[1:lg])/lg) + (1-vartheta)*(-sum(sigma[1:ls])/ls))

#Constraints
@constraints(model, begin

U*G == E;                                      #eq (15)
abs.(U)*ones(lg) <= ones(le);                  #eq (16)

G*(A-L*C) == H*G;                              #eq (17)
G*Bp == F1*P;                                  #eq (18)
# G*L*Dn == F2*N;                              #eq (19)

# abs.(H)*ones(lg) + abs.(F1)*ones(lp) + abs.(F2)*ones(ln) <= lambda*ones(lg);  #eq (20)
# abs.(H)*rho + abs.(F1)*ones(lp) + abs.(F2)*ones(ln) <= rho;                   #eq (21)

abs.(H)*ones(lg) + abs.(F1)*ones(lp) <= lambda*ones(lg);  #eq (20) whithout output disturbances
abs.(H)*rho + abs.(F1)*ones(lp) <= rho;                   #eq (21) whithout output disturbances

# abs.(H)*ones(lg) + abs.(F2)*ones(ln) <= lambda*ones(lg); #eq (20) whithout state disturbances
# abs.(H)*rho  + abs.(F2)*ones(ln) <= rho;                 #eq (20) whithout state disturbances

V*G == I(nx);                                   #eq (22)

T*S == G;                                       #eq (26)
abs.(T)*sigma[1:ls] <= ones(lg);                #eq (27)

U0*X0 == G;                                     #eq (31)
abs.(U0)*ones(lx0) <= ones(lg);                 #eq (32)
end )

#Prompt print and optimization execution
println(model)
optimize!(model)
print(solution_summary(model))

#Save variables values
L = value.(L)
G = value.(G)
H = value.(H)
U = value.(U)
F1 = value.(F1)
F2 = value.(F2)
V = value.(V)
rho = value.(rho)
lambda = value.(lambda)
sigma = value.(sigma)
T = value.(T)
U0 = value.(U0)

#Export solution to .csv files
writedlm("L.csv", L,',')
writedlm("G.csv", G,',')
writedlm("H.csv", H,',')
writedlm("U.csv", U,',')
writedlm("F1.csv", F1,',')
writedlm("F2.csv", F2,',')
writedlm("V.csv", V,',')
writedlm("rho.csv", rho,',')
writedlm("lambda.csv", lambda,',')
writedlm("sigma.csv", sigma,',')
writedlm("T.csv", T,',')
writedlm("U0.csv", U0,',')
writedlm("vartheta.csv", vartheta,',')

#Export solution summary to a .txt
open("solution.txt", "a") do io
  print(io, solution_summary(model; verbose = true))
close(io)
end
