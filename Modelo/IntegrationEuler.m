function [x_total_next] = IntegrationEuler(x_total,u,T)
%X = [x,y,z,vx,vy,vz,p,q,r,w_alpha2,w_alpha3,w_alpha4,w_alpha5,rB11,rB12,rB13,rB21,rB22,rB23,rB31,rB32,rB33,r_A2_11,r_A2_13,r_A3_11,r_A3_13,r_A4_11,r_A4_13,r_A5_11,r_A5_13]

%U = [f2,f3,f4,f5,tau2,tau3,tau4,tau5]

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

% k1
fg1 = vetor_fg(R);
A1  = Matriz_A(R);
f1  = vetor_f(v,R);
B1  = Matriz_B(R);
k1  = A1\(f1 + fg1 + B1*u);

% k2
v2  = v + 0.5*T*k1;
f2  = vetor_f(v2,R);
k2  = A1\(f2 + fg1 + B1*u);

% k3
v3  = v + 0.5*T*k2;
f3  = vetor_f(v3,R);
k3  = A1\(f3 + fg1 + B1*u);

% k4
v4  = v + T*k3;
f4  = vetor_f(v4,R);
k4  = A1\(f4 + fg1 + B1*u);

%Aceleração RK4
a = (k1 + 2*k2 + 2*k3 + k4)/6;

%Velocidades
v = v + T*a;
p_IB = p_IB+T*V_IB;
V_IB = [v(1);v(2);v(3)];
W_IB = [v(4);v(5);v(6)];
W_alphas = [v(7);v(8);v(9);v(10)];
%posição do referencial B (x,y,z)


%Velocidades angulares de Ci em relação ao B visto de Ci
W_C2 =  W_alphas(1)*ay;
W_C3 =  W_alphas(2)*ay;
W_C4 =  W_alphas(3)*ay;
W_C5 =  W_alphas(4)*ay;


% Inytegração numerica das matrizes de rotação
R_IB = R_IB*(I3+0.5*S(T*W_IB))*inv(I3 -0.5*S(T*W_IB));
R_a2 = R_a2*(I3+0.5*S(T*W_C2))*inv(I3 -0.5*S(T*W_C2));
R_a3 = R_a3*(I3+0.5*S(T*W_C3))*inv(I3 -0.5*S(T*W_C3));
R_a4 = R_a4*(I3+0.5*S(T*W_C4))*inv(I3 -0.5*S(T*W_C4));
R_a5 = R_a5*(I3+0.5*S(T*W_C5))*inv(I3 -0.5*S(T*W_C5));

% Conversão das matrizes de rotação para vetores
vetor_R_IB = MatrixToVetor(R_IB,'xyz');
vetor_R_a2 = MatrixToVetor(R_a2,'y');
vetor_R_a3 = MatrixToVetor(R_a3,'y');
vetor_R_a4 = MatrixToVetor(R_a4,'y');
vetor_R_a5 = MatrixToVetor(R_a5,'y');

x_total_next =[p_IB;v;vetor_R_IB;vetor_R_a2;vetor_R_a3;vetor_R_a4;vetor_R_a5];

end

