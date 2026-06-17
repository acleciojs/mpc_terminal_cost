function collision_free = check_collision(Q_xi, Q, A, b)
% Verifica se o elipsoide e o politopo são disjuntos usando o Teorema 1
%
% De acordo com o Teorema 1:
% Se ?(Q,P) = 0, então Q(?,Q) ? P = ? (sem colisão)
%
% Parâmetros:
% Q_xi : vetor (3x1) - Centro do elipsoide
% Q : matriz (3x3) - Matriz de forma do elipsoide
% A : matriz (mx3) - Matriz de restrições do politopo
% b : vetor (mx1) - Vetor de constantes do politopo
%
% Retorna:
% collision_free - true se não há colisão, false caso contrário

    delta_val = delta_function(Q_xi, Q, A, b);
    
    % Usa uma tolerância numérica para evitar problemas de precisão
    tolerance = 1e-10;
    collision_free = (delta_val < tolerance);
end

% Função para criar a matriz Q do elipsoide a partir da orientação
