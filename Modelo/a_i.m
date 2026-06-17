
%Fun��o retorna a_yR e a_yL
function [a] = a_i(i,beta)
%beta - �ngulo de inclina��o das h�lices em dire��o � fuselagem
%i - 2,3,4,5
if(i == 2 || i ==5)
    a_yR =  (Rotacao(-beta,'x')')*[0;1;0];
    a = a_yR;
else
    a_yL =  (Rotacao(beta,'x')')*[0;1;0];
    a = a_yL;
end

