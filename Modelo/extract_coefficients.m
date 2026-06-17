function linear_coeffs = extract_coefficients(f, x)
 
% Extract variables from the function
vars = x;

% Initialize array to store linear coefficients
linear_coeffs = sym(zeros(1, numel(vars)));

% Compute derivatives and substitute variables to get coefficients
for i = 1:numel(vars)
    deriv = diff(f, vars(i));
    linear_coeffs(i) = subs(deriv, vars, zeros(1, numel(vars)));
end

% Display results
disp('Linear Coefficients:');
disp(linear_coeffs);
end
