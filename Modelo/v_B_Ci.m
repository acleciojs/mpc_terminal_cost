function [v_BC] = v_B_Ci(omega_CiCi,d_Ai_Ci,R_A)
%alpha - angulos de inclinação dos servomotores
%beta - ângulo de inclinação das hélices em direção à fuselagem
%i - 2,3,4,5
%d_Ai_Ci - distância entre referencial Ai e o centro de massa Ci  
%R_A  - Matriz de rotação de B para A_i

v_BC = R_A*S(omega_CiCi)*d_Ai_Ci;
end

