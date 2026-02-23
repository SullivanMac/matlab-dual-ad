% Minimum workiog example for autodiff using ndual

f = @(t) exp(-t)*log(t)+6*sin(t^2); % A generic in-line function 

t = 8.532; % Real number to evaluate derivatives at
order = 5; % Number of derivatives to evaluate
tDual = ndual([t,1],order); % Form t + 1ε, tracking coefficients powers up to order ε^5

values = f(tDual); % Autodiff step

disp(values.coefficients) %  f^{(k)}(t)/k!, k=0,1,...,5