%% Constants
Nx = 390;
Ny = Nx;
L = 0.05;
kappa = 20;
Ttop = 20;
Tbot = 90;

% Function to minimize
Flux = @(a) HeatFlux_with_Grad(a, L, Nx, Ny, kappa, Ttop, Tbot);

x = (0:L/Nx:L).';  % Define x values as a column vector

a = zeros(15,1); % Initialize the coefficients as zeroes

nvar = size(a,1); % number of design variables
Aineq = zeros(2*(Nx+1),nvar);
bineq = zeros(2*(Nx+1),1);
for i = 1:(Nx+1)
  % first, the upper bound
  Aineq(i,1) = 1.0; % this coefficient corresponds to variable a_1
  for k = 2:nvar
    Aineq(i,k) = sin(2*pi*(k-1)*x(i)/L); % this coefficient corresponds to variable a_k
  end
  bineq(i) = 0.05; % the upper bound value
  % next, the lower bound; we use ptr to shift the index in Aineq and bineq
  ptr = Nx+1;
  Aineq(ptr+i,1) = -1.0; % note the negative here!!! fmincon expects inequality in a form A*x < b
  for k = 2:nvar
    Aineq(ptr+i,k) = -sin(2*pi*(k-1)*x(i)/L); % again, a negative
  end
  bineq(ptr+i) = -0.01; % negative lower bound
end


% Initial guess for the optimization
x0 = ones(nvar, 1) .* 0.01;  % Set initial guess to be rand integers

% Set optimization options for fmincon
options = optimoptions(@fmincon,'Algorithm','sqp','SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, 'Display', 'iter', 'Diagnostics', 'on');

% Call fmincon to maximize the flux (minimize -flux)
[a_opt, fval] = fmincon(Flux, x0, Aineq, bineq, [], [], [], [], [], options);

% 'a_opt' will be the optimized design variables
% 'fval' will be the minimized reciprocal flux

Fin_Flux = 1/fval; % Maximized Flux
height = HeatExchangerBuilder(a_opt, Nx, L);

plot(x,height)
title('Profile of the Optimized Heat Exchanger')
xlabel('Width (m)')
ylabel('Thickness of the Heat Exchanger (m)')
