
%Função retorna vetor de posição dos centros massa de cada 
%propulsor em relação a referencial do corpo B
function [p_BCi] = p_B_Ci(d_C_A,d_A_B,R_AnB)
%d_C_A - distância entre o centro de massa corpo principal da aeronave e o referencial A_i
%d_A_B - distância entre o referecial B da aeronave e o referencial A_i
%R_AnB - Matriz de rotação do referencial A_I para referencial B
p_BCi = R_AnB*d_C_A+d_A_B;
end

