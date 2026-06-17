
function [R_BI] = matrix_R_BI(eta)
%angulos de Euler da aeronave
phi_x = eta(1);
theta_y = eta(2);
psi_z = eta(3);
%Matriz de rotação em torno do eixo x
R_x= Rotacao(phi_x,'x');
%Matriz de rotação em torno do eixo y
R_y= Rotacao(theta_y,'y');
%Matriz de rotação em torno do eixo z
R_z= Rotacao(psi_z,'z');
%Matriz de rotação entre o referencial inercial com o do corpo da aeronave
R_BI = R_z*R_y*R_x;

end

