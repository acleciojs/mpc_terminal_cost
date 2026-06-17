
%Função retorna matriz de rotação entre o corpo B e os referenciais de cada
%propulsor n
function [R_AnB] = matrix_R_AnB(a,beta,n)
%n = 2,3,4,5
alpha = a(n-1);

if(n ==2 ||  n ==5)
  %propulsor 2 e 4
  R_x_beta = Rotacao(-beta,'x');
else
  %propulsor 3 e 5
  R_x_beta = Rotacao(beta,'x');
end
  R_y_alpha = Rotacao(alpha,'y');
  %Matriz de rotação entre o corpo B e o referncial A_n
  R_AnB  = R_y_alpha*R_x_beta;
end

