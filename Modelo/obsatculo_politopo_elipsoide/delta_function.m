function delta = delta_function(Q_xi, Q, A, b)
% Calcula a função ?(Q,P) da equação (14)
%
% ?(Q,P) = ?[w(Q,S_i(a_i,b_i))]_+ para i = 1,...,m
% onde [?]_+ = max{?, 0}
%
% Parâmetros:
% Q_xi : vetor (3x1) - Centro do elipsoide (?)
% Q : matriz (3x3) - Matriz de forma do elipsoide
% A : matriz (mx3) - Matriz de restrições do politopo
% b : vetor (mx1) - Vetor de constantes do politopo
%
% Retorna:
% delta - Valor da função ?

    [m, ~] = size(A);
    product = 1;
    
    for i = 1:m
        % Obtém o i-ésimo semi-espaço
        a_i = A(i, :)';
        b_i = b(i);
        
        % Calcula w para o i-ésimo semi-espaço
        w_val = w_distance(Q_xi, Q, a_i, b_i);
        
        % Aplica a função [·]_+ = max{·, 0}
        w_plus = max(w_val, 0);
        
        % Acumula no produto
        product = product * w_plus;
    end
    
    delta = product;
end

