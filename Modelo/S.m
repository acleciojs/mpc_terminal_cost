%Função que retorna a matriz S com base no vetor de entrada,tal que
%derivada(R) = RS(omega)
%input = omega
function [out] = S(input)
i = input(1);
j = input(2);
k = input(3);

out= [0,-k,j;k,0,-i;-j,i,0];
end

