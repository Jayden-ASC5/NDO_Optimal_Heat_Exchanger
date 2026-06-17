function [maxflux, grad] = HeatFlux_with_Grad(a, L, Nx, Ny, kappa, Ttop, Tbot)
    % This function obtains the heat flux through a heat exchanger defined 
    % by h
    % Inputs:
    %   a = the coefficients of the Fourier series (the design variables)
    %   Nx = number of points on the x-axis
    %   Ny = number of points on the y-axis
    %   kappa = thermal conductivity of the material
    %   L = the length of the Heat Exchanger
    %   Ttop = air temperature 
    %   Tbot = water temperature
    % Outputs:
    %   f = the reciprocal of the heat flux per unit length out of 
    %   top/bottom boundary
    %   grad = the reciprocal of the gradient of the heat flux per unit 
    %   length out of top/bottom boundary obtained through the complex step 
    %   method

    %% Calculate the flux
    h = HeatExchangerBuilder(a, Nx, L);
    [flux, ~, ~, ~] = CalcFlux(L, h, Nx, Ny, kappa, Ttop, Tbot);  % Function to maximize
    
    maxflux = 1 ./ flux; % Taking the reciprocal to maximize but also works negating

    %% Compute gradient using complex-step approximation
    epsilon = 1e-20;  % Small complex-step size
    grad = zeros(length(a), 1);  % Initialize gradient with zeroes

    for i = 1:length(a)
        a_step = a;  % Copy the original coefficients
        a_step(i) = a_step(i) + 1i * epsilon;  % Perturb with complex step
        h_step = HeatExchangerBuilder(a_step, Nx, L);  % Recalculate h with perturbed coefficients
        [flux_step,~,~,~] = CalcFlux(L, h_step, Nx, Ny, kappa, Ttop, Tbot);  % Recalculate flux
        maxflux_step = 1 ./ flux_step;

        % Approximate the derivative with the complex-step
        grad(i) = imag(maxflux_step) / epsilon;
        
    end
    
end