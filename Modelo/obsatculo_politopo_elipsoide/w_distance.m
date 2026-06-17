

  


function w_val = w_distance(Q_xi, Q, S_i_a, S_i_b)
% Calcula a função de distância entre um elipsoide e um semi-espaço.
% 
% Equação (13): w(Q(?,Q), S_i(a_i,b_i)) = (b_i - a_i·? + (a_i·Q·a_i^T)^(1/2)) / (a_i·a_i^T)^(1/2)
%
% Parâmetros:
% Q_xi : vetor (3x1) - Centro do elipsoide (?)
% Q : matriz (3x3) - Matriz de forma do elipsoide
% S_i_a : vetor (3x1) - Vetor normal do hiperplano (a_i)
% S_i_b : escalar - Termo constante do hiperplano (b_i)
%
% Retorna:
% w_val - Valor da função w

    % Verifica e garante que os vetores estão no formato correto
    Q_xi = Q_xi(:);  % Garante que é vetor coluna
    S_i_a = S_i_a(:); % Garante que é vetor coluna
    
    % b_i - a_i·?
    term1 = S_i_b - S_i_a' * Q_xi;
    
    % (a_i·Q·a_i^T)^(1/2)
    term2 = sqrt(S_i_a' * Q * S_i_a);
    
    % (a_i·a_i^T)^(1/2)
    denominator = sqrt(S_i_a' * S_i_a);
    
    % Calcula w
    w_val = (term1 + term2) / denominator;
end



% Exemplo de uso PRÁTICO:

% Para executar o exemplo, chame:
% main_example()