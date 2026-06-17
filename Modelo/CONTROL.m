syms eta_Bx eta_By eta_Bz 
syms eta_a2x eta_a2y eta_a2z
syms eta_a3x eta_a3y eta_a3z
syms eta_a4x eta_a4y eta_a4z
syms eta_a5x eta_a5y eta_a5z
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
x = [vx,vy,vz,wbx,wby,wbz,wa2,wa3,wa4,wa5];
du =[du1,du2,du3,du4,du5,du6,du7,du8];
eta_B = [eta_Bx,eta_By,eta_Bz];
eta_a2 = [eta_a2x,eta_a2y,eta_a2z];
eta_a3 = [eta_a3x,eta_a3y,eta_a3z];
eta_a4 = [eta_a4x,eta_a4y,eta_a4z];
eta_a5 = [eta_a5x,eta_a5y,eta_a5z];
dv = [dvx,dvy,dvz];
dw = [dwbx,dwby,dwbz];
da = [dwa2,dwa3,dwa4,dwa5];

v = [vx,vy,vz];
w = [wbx,wby,wbz];
wa = [wa2,wa3,wa4,wa5];
R = {Rb*(eye(3)+S([eta_Bx,eta_By,eta_Bz])),...
    R2*(eye(3)+S([eta_a2x,eta_a2y,eta_a2z])),...
    R3*(eye(3)+S([eta_a3x,eta_a3y,eta_a3z])),...
    R4*(eye(3)+S([eta_a4x,eta_a4y,eta_a4z])),...
    R5*(eye(3)+S([eta_a5x,eta_a5y,eta_a5z]))};
M_bar = sym(eye(28));  % Use sym(eye(...)) para matriz simbólica

% Cria a matriz simbólica M
M = Matriz_A(R);  % Supondo que Matriz_A(R) retorne uma matriz simbólica 10x10

% Atribui M à submatriz de M_bar
M_bar(4:3+10, 4:3+10) = M;  % Índices 4 a 13 (10 elementos)
M_valor = subs(M_bar, [rb11,rb12,rb13,rb21,rb22,rb23,rb31,rb32,rb33,ra2_11 ra2_13,ra3_11 ra3_13,ra4_11 ra4_13,ra5_11 ra5_13], [1,0,0,0,1,0,0,0,1,1,0,1,0,1,0,1,0]);
a_valor = subs(a(:,1:28), [rb11,rb12,rb13,rb21,rb22,rb23,rb31,rb32,rb33,ra2_11 ra2_13,ra3_11 ra3_13,ra4_11 ra4_13,ra5_11 ra5_13,px,py,pz,x,u], [1,0,0,0,1,0,0,0,1,1,0,1,0,1,0,1,0,ones(1,13),ones(1,8)]);


A = inv(M_valor)*a_valor;
B = inv(M_bar)*B;


n = 20; % Número de estados
C = []; % Inicializa a matriz de controlabilidade

for i = 0:n-1
    C = [C, A^i * B]; % Concatena colunas
end

rank(C)