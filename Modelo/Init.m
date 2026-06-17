function [x0_f] = Init(x0)
% X0 = [x,y,z,u,v,w,p,q,r,w_alpha2,w_alpha3,w_alpha4,w_alpha5,phi,theta,psi,alpha2,alpha3,alpha4,alpha5]

[d_C1B,dAB,dCA,m,beta,I] = parametros();
%angulos de euler inciais
phi0 = x0(14);
theta0 = x0(15);
psi0 = x0(16);
%angulos dos servos motores iniciais
alphas  = [x0(17);x0(18);x0(19);x0(20)];


%matrizes de rotação iniciais
R_IB0 = matrix_R_BI([phi0;theta0;psi0]);
R_C20 = matrix_R_AnB(alphas,beta,2);
R_C30 = matrix_R_AnB(alphas,beta,3);
R_C40 = matrix_R_AnB(alphas,beta,4);
R_C50 = matrix_R_AnB(alphas,beta,5);

%conversão de matrizes em vetores
[vetor_R_IB0] = MatrixToVetor(R_IB0,'xyz');
vetor_R_C20 = MatrixToVetor(R_C20,'y');
vetor_R_C30 = MatrixToVetor(R_C30,'y');
vetor_R_C40 = MatrixToVetor(R_C40,'y');
vetor_R_C50 = MatrixToVetor(R_C50,'y');

%vetor inicial de saida
x0_f = [x0(1);x0(2);x0(3);x0(4);x0(5);x0(6);x0(7);x0(8);x0(9);x0(10);x0(11);x0(12);x0(13);vetor_R_IB0;vetor_R_C20;vetor_R_C30;vetor_R_C40;vetor_R_C50];
end

