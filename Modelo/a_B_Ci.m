
%Função retorna acelaração do propulsor i em relação a referencial do
%corpo B
function [a_c] = a_B_Ci(w_BCi,d_Ai_Ci,d_w_BCi,R_A)
%Matriz de rotação - R_A

%Aceleração do propulsor i em relação a referencial B
a_c = R_A*axb(w_BCi,axb(w_BCi,d_Ai_Ci))+R_A*axb(d_w_BCi,d_Ai_Ci);
end

