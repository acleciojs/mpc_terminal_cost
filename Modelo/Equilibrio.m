function [u_eq] = Equilibrio(x_total)
ay = [0;1;0];
%identidade
I3 = eye(3);
%parametros da aeronave
[d_C1B,dAB,dCA,m,beta,I] = parametros();

%Vetores dos estados do sistema
p_IB = [x_total(1);x_total(2);x_total(3)];

V_IB = [x_total(4);x_total(5);x_total(6)];
W_IB = [x_total(7);x_total(8);x_total(9)];
W_alphas = [x_total(10);x_total(11);x_total(12);x_total(13)];
v = [V_IB;W_IB;W_alphas];

%vetores das matrizes de rotação
vetor_R_IB = [x_total(14);x_total(15);x_total(16);x_total(17);x_total(18);x_total(19);x_total(20);x_total(21);x_total(22)];
vetor_R_a2 = [x_total(23);x_total(24)];
vetor_R_a3 = [x_total(25);x_total(26)];
vetor_R_a4 = [x_total(27);x_total(28)];
vetor_R_a5 = [x_total(29);x_total(30)];

%Conversao dos vetores para matrizes de rotacao

R_a2 = VetorToMatrix(vetor_R_a2);
R_a3 = VetorToMatrix(vetor_R_a3); 
R_a4 = VetorToMatrix(vetor_R_a4); 
R_a5 = VetorToMatrix(vetor_R_a5); 

R_beta_25 = Rotacao(-beta,'x');
R_beta_34 = Rotacao(beta,'x');

R_IB = VetorToMatrix(vetor_R_IB);

R_C2 = R_a2*R_beta_25;
R_C3 = R_a3*R_beta_34; 
R_C4 = R_a4*R_beta_34; 
R_C5 = R_a5*R_beta_25; 
R = {R_IB,R_C2,R_C3,R_C4,R_C5};
%


%A*aceleracoes = f+fg+B*u
fg = vetor_fg(R);
A = Matriz_A(R);
f = vetor_f(v,R);
B = Matriz_B(R);


% Definir os limites superior e inferior para u
% u_max = [110, 110, 110,110, 2, 2, 2, 2]';
% u_min = [0, 0, 0, 0, -2, -2, -2, -2]';
% 
% % Resolver o sistema com restri��es
% u_eq = lsqlin(B, -f-fg, [], [], [], [], u_min, u_max)
u_eq = B\(-f-fg)
x_p = f+fg+B*u_eq;
% x_p2 = f+fg+B*u_eq2
end

