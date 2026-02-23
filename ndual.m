classdef ndual
    % Generalization of dual numbers, objects of the form x0+x1*ε+x2*ε^2+...+xn*ε^n for real/complex x0,...,xn.
    % These act as polynomials in ε with the law ε^(n+1)=0. Formally they are objects in the quotient ring C[ε]/(ε^(n+1)) (C the complex numbers).
    % For a function f, evaluating f(x+ε) returns a0+a1*ε+ a2*ε^2 + ... + an*ε^n where ak = f^(k)(x)/k!.
    % For polynomials this is automatic. For other built-in function the effect is achieved by operator overloading.

    properties
        coefficients   % row vector of real/complex numbers [a0, a1, ..., an]
    end
    
    methods
        % Constructor
        function object = ndual(x, order)
            if nargin == 0
                object.coefficients = 0;
            elseif nargin == 1 % If x is a scalar, ndual(x,n) creates x + 0ε + ... + 0ε^n
                if isa(x,'ndual')
                    object = x; 
                elseif isvector(x) % If x = [x0 ... xn] then ndual(x) creates x0 + x1*ε + ... + xn*ε^n
                    object.coefficients = x(:).'; 
                else
                    object.coefficients = x; 
                end
 
            elseif nargin == 2 % If x = [x0 ... xm] for m<n then ndual(x,n) creates x0 + x1*ε + ... + xm*ε^m + 0*ε^m+1 + ... + 0ε^n
                if ~isvector(x)
                    error('Input x must be scalar or vector.')
                end
                x = x(:).';   % Force row vector
                object.coefficients = zeros(1, order+1);
                m = min(length(x), order+1);
                object.coefficients(1:m) = x(1:m);
            end
        end
        
        % Order
        function n = order(object)
            n = length(object.coefficients)-1;
        end
        
        % Display
        function disp(object)
            % Helper for printing a single coefficient
            function s = coef2str(c)
                if abs(c) < 1e-12
                    s = '0';
                elseif isreal(c)
                    s = sprintf('%.3g', c);
                else
                    s = sprintf('(%.3g + %.3gi)', real(c), imag(c));
                end
            end
        
            % First coefficient
            fprintf('%s', coef2str(object.coefficients(1)));
        
            % Higher-order coefficients
            for k = 1:object.order
                c = object.coefficients(k+1);
                if abs(c) < 1e-12
                    continue; % skip tiny coefficients
                end
                fprintf(' + %sε^%d', coef2str(c), k);
            end
        
            fprintf('\n');
        end

        %%%%% Overloading basic operators to accept/output ndual %%%%%

        % Addition
        function sum = plus(a,b)
            [a,b] = ndual.promote(a,b);
            sum = ndual(a.coefficients + b.coefficients);
        end
        
        % Subtraction
        function difference = minus(a,b)
            [a,b] = ndual.promote(a,b);
            difference = ndual(a.coefficients - b.coefficients);
        end
        
        % Unary minus
        function minus = uminus(a)
            minus = ndual(-a.coefficients);
        end
        
        % Multiplication (discrete convolution / polynomials multiplication mod ε^(n+1))
        function times = mtimes(a,b)
            [a,b] = ndual.promote(a,b);
            n = a.order;
            
            productCoefficients = zeros(1,n+1);
            for k = 0:n
                for j = 0:k
                    productCoefficients(k+1) = productCoefficients(k+1) + a.coefficients(j+1)*b.coefficients(k-j+1);
                end
            end
            times = ndual(productCoefficients);
        end
        
        % Division via power series inversion (finding quotient series mod ε^(n+1) by usual recursive method)
        function quotient = mrdivide(a,b)
            [a,b] = ndual.promote(a,b);
            n = a.order;
            
            quotientCoefficients = zeros(1,n+1);
            quotientCoefficients(1) = a.coefficients(1)/b.coefficients(1);
            
            for k = 1:n
                s = 0;
                for j = 1:k
                    s = s + b.coefficients(j+1)*quotientCoefficients(k-j+1);
                end
                quotientCoefficients(k+1) = (a.coefficients(k+1) - s)/b.coefficients(1);
            end
            
            quotient = ndual(quotientCoefficients);
        end
        
        % Power (integer only for now)
        function power = mpower(a,k)
            if k==0
                power = ndual(1, a.order);
                return
            end
            power = a;
            for i=2:k
                power = power*a;
            end
        end
        
        %%%%% Overloading elementary functions to accept/output ndual %%%%%
        
        % Exponential
        function out = exp(a)
            n = a.order;
            c = zeros(1,n+1);
            c(1) = exp(a.coefficients(1));
            
            % More discrete convolution using standard power series of exp
            for k=1:n
                s = 0;
                for j=1:k
                    s = s + j*a.coefficients(j+1)*c(k-j+1);
                end
                c(k+1) = s/k;
            end
            
            out = ndual(c);
        end
        
        % Logarithm
        function out = log(a)
            n = a.order;
            c = zeros(1,n+1);
            c(1) = log(a.coefficients(1));
            
            for k=1:n
                s = 0;
                for j=1:k-1
                    s = s + j*c(j+1)*a.coefficients(k-j+1);
                end
                c(k+1) = (a.coefficients(k+1) - s/k)/a.coefficients(1);
            end
            
            out = ndual(c);
        end
        
        % Sine
        function out = sin(x)
            out = (exp(1i*x) - exp(-1i*x)) / (2*1i); % Just reusing the exp for convenience
            out.coefficients = real(out.coefficients);
        end
        
        % Cosine
        function out = cos(x)
            out = (exp(1i*x) + exp(-1i*x)) / 2;
            out.coefficients = real(out.coefficients);
        end
        
    end
    
    %%%%% Static methods %%%%% 

    methods(Static)     
        % Promote scalars
        function [a,b] = promote(a,b)
            % Make them both dual if they are not already
            if ~isa(a,'ndual')
                a = ndual(a, b.order);
            end
            if ~isa(b,'ndual')
                b = ndual(b, a.order);
            end
            
            % Make sure the orders are the same
            n = max(a.order,b.order);
            
            if a.order < n
                a.coefficients(end+1:n+1) = 0;
            end
            if b.order < n
                b.coefficients(end+1:n+1) = 0;
            end
        end
        
        %% TO ADD: series composition helper function. 

    end
end