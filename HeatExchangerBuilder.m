function height = HeatExchangerBuilder(a, Nx, L) 
% This function creates the curve for the heat exchanger
% Inputs:
%   a = the coefficients of the Fourier series (the design variables)
%   Nx = number of points
%   L = the length of the Heat Exchanger
% Outputs:
%   height = an array with the points that create the heat exchanger

x = (0:L/Nx:L).';  % Define x values as a column vector

% Initialize height with a(1)
height = a(1) * ones(size(x));

% Add the sine terms of the Fourier series
for n = 2:length(a)
    height = height + (a(n) * sin((2 * pi * (n-1) * x)/L));
end
