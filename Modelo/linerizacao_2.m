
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
B = Matriz_B(R);
B = [zeros(3,8);B;zeros(7,8)];
fc = vetor_f(x+dx,R);

fg = vetor_fg(R);
fc = [(dv+v)';fc;dw'-S(w)*eta_B';...
dwa2-a_i(2,beta)'*S(a_i(2,beta)*wa2)*a_i(2,beta)*eta_a2;...
dwa3-a_i(3,beta)'*S(a_i(3,beta)*wa3)*a_i(3,beta)*eta_a3;...
dwa4-a_i(4,beta)'*S(a_i(4,beta)*wa4)*a_i(4,beta)*eta_a4;...
dwa5-a_i(5,beta)'*S(a_i(5,beta)*wa5)*a_i(5,beta)*eta_a5];
x_ext = [dpx,dpy,dpz,dx,eta_B,eta_a2,eta_a3,eta_a4,eta_a5];
du = zeros(1,8);
f1 = fc(1) + B(1, 1:end) * (u + du)';
a1 = extract_coefficients(f1, x_ext);

f2 = fc(2) + B(2, 1:end) * (u + du)';
a2 = extract_coefficients(f2, x_ext);

f3 = fc(3) + B(3, 1:end) * (u + du)';
a3 = extract_coefficients(f3, x_ext);

f4 = fc(4) + B(4, 1:end) * (u + du)';
a4 = extract_coefficients(f4, x_ext);

f5 = fc(5) + B(5, 1:end) * (u + du)';
a5 = extract_coefficients(f5, x_ext);

f6 = fc(6) + B(6, 1:end) * (u + du)';
a6 = extract_coefficients(f6, x_ext);

f7 = fc(7) + B(7, 1:end) * (u + du)';
a7 = extract_coefficients(f7, x_ext);

f8 = fc(8) + B(8, 1:end) * (u + du)';
a8 = extract_coefficients(f8, x_ext);

f9 = fc(9) + B(9, 1:end) * (u + du)';
a9 = extract_coefficients(f9, x_ext);

f10 = fc(10) + B(10, 1:end) * (u + du)';
a10 = extract_coefficients(f10, x_ext);

f11 = fc(11) + B(11, 1:end) * (u + du)';
a11 = extract_coefficients(f11, x_ext);

f12 = fc(12) + B(12, 1:end) * (u + du)';
a12 = extract_coefficients(f12, x_ext);

f13 = fc(13) + B(13, 1:end) * (u + du)';
a13 = extract_coefficients(f13, x_ext);

f14 = fc(14) + B(14, 1:end) * (u + du)';
a14 = extract_coefficients(f14, x_ext);

f15 = fc(15) + B(15, 1:end) * (u + du)';
a15 = extract_coefficients(f15, x_ext);

f16 = fc(16) + B(16, 1:end) * (u + du)';
a16 = extract_coefficients(f16, x_ext);

f17 = fc(17) + B(17, 1:end) * (u + du)';
a17 = extract_coefficients(f17, x_ext);

f18 = fc(18) + B(18, 1:end) * (u + du)';
a18 = extract_coefficients(f18, x_ext);

f19 = fc(19) + B(19, 1:end) * (u + du)';
a19 = extract_coefficients(f19, x_ext);

f20 = fc(20) + B(20, 1:end) * (u + du)';
a20 = extract_coefficients(f20, x_ext);

% f21 = fc(21) + B(21, 1:end) * (u + du)';
% a21 = extract_coefficients(f21, x_ext);
% 
% f22 = fc(22) + B(22, 1:end) * (u + du)';
% a22 = extract_coefficients(f22, x_ext);
% 
% f23 = fc(23) + B(23, 1:end) * (u + du)';
% a23 = extract_coefficients(f23, x_ext);
% 
% f24 = fc(24) + B(24, 1:end) * (u + du)';
% a24 = extract_coefficients(f24, x_ext);
% 
% f25 = fc(25) + B(25, 1:end) * (u + du)';
% a25 = extract_coefficients(f25, x_ext);
% 
% f26 = fc(26) + B(26, 1:end) * (u + du)';
% a26 = extract_coefficients(f26, x_ext);
% 
% f27 = fc(27) + B(27, 1:end) * (u + du)';
% a27 = extract_coefficients(f27, x_ext);
% 
% f28 = fc(28) + B(28, 1:end) * (u + du)';
% a28 = extract_coefficients(f28, x_ext);

disp('fim da linerização')

% Construindo o vetor a
a = [a1; a2; a3; a4; a5; a6; a7; a8; a9; a10; a11; a12; a13; a14; a15; a16; a17; a18; a19; a20];
a = a(:,1:20);
%Inicializa M_bar como matriz simbólica (não numérica)
M_bar = sym(eye(20));  % Use sym(eye(...)) para matriz simbólica
R_atual ={Rb,R2,R3,R4,R5};
% Cria a matriz simbólica M
M = Matriz_A(R_atual);  % Supondo que Matriz_A(R) retorne uma matriz simbólica 10x10
save file.mat M B a
R_num = {eye(3),eye(3),eye(3),eye(3),eye(3)};
B = Matriz_B(R_num);
B = [zeros(3,8);B;zeros(7,8)];
% Atribui M à submatriz de M_bar
M_bar(4:3+10, 4:3+10) = M;  % Índices 4 a 13 (10 elementos)
M_valor = subs(M_bar, [rb11,rb12,rb13,rb21,rb22,rb23,rb31,rb32,rb33,ra2_11,ra2_13,ra3_11,ra3_13,ra4_11,ra4_13,ra5_11,ra5_13], [1,0,0,0,1,0,0,0,1,1,0,1,0,1,0,1,0]);
a_valor = subs(a, [rb11,rb12,rb13,rb21,rb22,rb23,rb31,rb32,rb33,ra2_11,ra2_13,ra3_11,ra3_13,ra4_11,ra4_13,ra5_11,ra5_13,px,py,pz,x,u], [1,0,0,0,1,0,0,0,1,1,0,1,0,1,0,1,0,ones(1,13),ones(1,8)]);
%B_valor = subs(B, [rb11,rb12,rb13,rb21,rb22,rb23,rb31,rb32,rb33,ra2_11,ra2_13,ra3_11,ra3_13,ra4_11,ra4_13,ra5_11,ra5_13]);

disp('Obtenção de A e B')
A = inv(double(M_valor))*double(a_valor);
B = inv(double(M_valor))*B;
disp('A e B Obtidas')
%%
n = 3; % Número de estados
C = []; % Inicializa a matriz de controlabilidade

for i = 0:n-1
    C = [C, A^i * B]; % Concatena colunas
end

rank(C)