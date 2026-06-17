% Mesh convergence parameters
mesh_sizes = (150:10:450); % Example mesh sizes to test
flux_values = zeros(size(mesh_sizes));      % Store final flux values
kappa = 20;
Ttop = 20;
Tbot = 90;
L = 0.05;
Nx = 150;
Ny = Nx;

% Set optimization options for fmincon outside of loop
options = optimoptions(@fmincon,'Algorithm','active-set','SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, 'display', 'iter');
a = zeros(15,1); % Initialize the coefficients as zeroes

nvar = size(a,1); % number of design variables
    
% Update x based on the new mesh size
x = (0:L/Nx:L).'; 
    
% Rebuild Aineq and bineq for the new mesh size
Aineq = zeros(2*(Nx+1),nvar);
bineq = zeros(2*(Nx+1),1);
    for i = 1:(Nx+1)
        Aineq(i,1) = 1.0;
        for k = 2:nvar
            Aineq(i,k) = sin(2*pi*(k-1)*x(i)/L);
        end
        bineq(i) = 0.05;
        ptr = Nx+1;
        Aineq(ptr+i,1) = -1.0;
        for k = 2:nvar
            Aineq(ptr+i,k) = -sin(2*pi*(k-1)*x(i)/L);
        end
        bineq(ptr+i) = -0.01;
    end
    
% Initial guess for optimization
x0 = ones(nvar, 1) .* 0.01; 
% Function to minimize
Flux = @(a) HeatFlux_with_Grad(a, L, Nx, Ny, kappa, Ttop, Tbot);
% Run fmincon for the current mesh size
[a_opt, fval] = fmincon(Flux, x0, Aineq, bineq, [], [], [], [], [], options);

for j = 1:length(mesh_sizes)
    Nx = mesh_sizes(j);
    Ny = Nx;
    Fluxloop = HeatFlux_with_Grad(a_opt, L, Nx, Ny, kappa, Ttop, Tbot);
    
    % Store the final flux for this mesh size
    flux_values(j) = 1 / Fluxloop; % Maximized flux (reciprocal of fval)
    
    % Display results for this mesh size
    fprintf('Mesh size: %d x %d, Final Flux: %.5f\n', Nx, Ny, flux_values(j));
end

% Plot the convergence of the flux with respect to mesh size
figure;
plot(mesh_sizes, flux_values, '-o');
xlabel('Mesh size (Nx = Ny)');
ylabel('Maximized Flux');
title('Mesh Convergence Test for 15 Design Variables');
