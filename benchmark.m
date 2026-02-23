% Comparison of the speed of autodiff vs symbolic for the mwe

t = 8.532; % Point to evaluate at
order = 5; % Number of derivatives to eval to  

format long

% Dual evaluation of in-line function
tic
f = @(t) exp(-t)*log(t)+6*sin(t^2); % A generic in-line function 
tDual = ndual([t,1],6); % t + ε, tracking coefficients powers up to order ε^6
values = f(tDual); % f(t)+f'(t)+f''(t)/2!+f'''(t)/3!+...
dualFifthDerivative = values.coefficients(6)*factorial(5); % f'''''(t)/5! 
time1 = toc;
fprintf('Autodiff returned %f in %f seconds.\n',dualFifthDerivative,time1)

syms u
% Comparison with standard symbolic diff (requires syms package)
tic
fSym = exp(-u)*log(u) + 6*sin(u^2); % Symbolic version of f
dfSym = diff(fSym,u,5);
standardFifthDerivative = eval(subs(dfSym,u,t));
time2 = toc;
fprintf('Symbolic diff returned %f in %f seconds.\n\n',standardFifthDerivative,time2)

fprintf('Autodiff was %f times faster than syms. Also note autodiff stored the first six derivatives of f.\n\n',time2/time1)