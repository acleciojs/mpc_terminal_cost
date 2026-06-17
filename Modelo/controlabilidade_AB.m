
clc
clear all
disp('iniciou....')
syms eta_Bx eta_By eta_Bz 
syms eta_a2
syms eta_a3
syms eta_a4
syms eta_a5
syms dvx dvy dvz
syms dwbx dwby dwbz
syms dwa2 dwa3 dwa4 dwa5
syms dpx dpy dpz 
syms du1 du2 du3 du4 du5 du6 du7 du8
syms vx vy vz
syms wbx wby wbz
syms wa2 wa3 wa4 wa5
syms px py pz 
syms u1 u2 u3 u4 u5 u6 u7 u8
syms rb11 rb12 rb13 rb21 rb22 rb23 rb31 rb32 rb33
syms ra2_11 ra2_13 
syms ra3_11 ra3_13
syms ra4_11 ra4_13
syms ra5_11 ra5_13
R2 = [ra2_11,0,ra2_13;0,1,0;-ra2_13,0,ra2_11];
R3 = [ra3_11,0,ra3_13;0,1,0;-ra3_13,0,ra3_11];
R4 = [ra4_11,0,ra4_13;0,1,0;-ra4_13,0,ra4_11];
R5 = [ra5_11,0,ra5_13;0,1,0;-ra5_13,0,ra5_11];
Rb = [rb11,rb12,rb13;rb21,rb22,rb23;rb31,rb32,rb33];
u =[u1,u2,u3,u4,u5,u6,u7,u8];
du =[du1,du2,du3,du4,du5,du6,du7,du8];
eta_B = [eta_Bx,eta_By,eta_Bz];

dv = [dvx,dvy,dvz];
dw = [dwbx,dwby,dwbz];
da = [dwa2,dwa3,dwa4,dwa5];

v = [vx,vy,vz];
w = [wbx,wby,wbz];
wa = [wa2,wa3,wa4,wa5];
beta = (5*pi)/180;
R = {Rb*(eye(3)+S([eta_Bx,eta_By,eta_Bz])),...
    R2*(eye(3)+S(a_i(2,beta)*eta_a2)),...
    R3*(eye(3)+S(a_i(3,beta)*eta_a3)),...
    R4*(eye(3)+S(a_i(4,beta)*eta_a4)),...
    R5*(eye(3)+S(a_i(5,beta)*eta_a5))};
dx = [dvx,dvy,dvz,dwbx,dwby,dwbz,dwa2,dwa3,dwa4,dwa5];
x = [vx,vy,vz,wbx,wby,wbz,wa2,wa3,wa4,wa5];
load file.mat
x_max = 10;
u_max = 80;
for i = 1:10
phi   = 2*pi*rand();
theta = 2*pi*rand();
psi   = 2*pi*rand();
eta = [phi, theta, psi];

alpha2 = 2*pi*rand();
alpha3 = 2*pi*rand();
alpha4 = 2*pi*rand();
alpha5 = 2*pi*rand();

R1_num = matrix_R_BI(eta);
R_beta_25 = Rotacao(-beta,'x');
R_beta_34 = Rotacao(beta,'x');
R2_num = R_beta_25*Rotacao(alpha2,'y');
R3_num = R_beta_34*Rotacao(alpha3,'y');
R4_num = R_beta_34*Rotacao(alpha4,'y');
R5_num = R_beta_25*Rotacao(alpha5,'y');
R_num = {R1_num,R2_num,R3_num,R4_num,R5_num};
R_vetor  =[MatrixToVetor(R1_num,'xyz')',MatrixToVetor(R2_num,'y')',MatrixToVetor(R3_num,'y')',MatrixToVetor(R4_num,'y')',MatrixToVetor(R5_num,'y')'];
B = Matriz_B(R_num);
B = [zeros(3,8);B;zeros(7,8)];
% Atribui M à submatriz de M_bar
M_bar = sym(eye(20));  % Use sym(eye(...)) para matriz simbólica

M_bar(4:3+10, 4:3+10) = M;  % Índices 4 a 13 (10 elementos)
M_valor = subs(M_bar, [rb11,rb12,rb13,rb21,rb22,rb23,rb31,rb32,rb33,ra2_11,ra2_13,ra3_11,ra3_13,ra4_11,ra4_13,ra5_11,ra5_13], R_vetor);
a_valor = subs(a, [rb11,rb12,rb13,rb21,rb22,rb23,rb31,rb32,rb33,ra2_11,ra2_13,ra3_11,ra3_13,ra4_11,ra4_13,ra5_11,ra5_13,px,py,pz,x,u], [R_vetor,x_max*rand(1,13),u_max*rand(1,8)]);
%B_valor = subs(B, [rb11,rb12,rb13,rb21,rb22,rb23,rb31,rb32,rb33,ra2_11,ra2_13,ra3_11,ra3_13,ra4_11,ra4_13,ra5_11,ra5_13]);

disp('Obtenção de A e B')
A = inv(double(M_valor))*double(a_valor);
B = inv(double(M_valor))*B;
disp('A e B Obtidas')

n = 3; % Número de estados
C = []; % Inicializa a matriz de controlabilidade

for i = 0:n-1
    C = [C, A^i * B]; % Concatena colunas
end

rank(C)
end