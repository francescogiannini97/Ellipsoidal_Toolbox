function ellOptions=ellOptions_fun()
% ELLOPTIONS_FUN - returns the options structure of the Ellipsoidal Toolbox.
% Options are cached: after editing this file MATLAB reloads it
% automatically; otherwise run 'clear ellOptions_fun'.

persistent cachedOptions
if isempty(cachedOptions)

ellOptions.version = '3.0';
ellOptions.abs_tol = 1e-7;
ellOptions.rel_tol = 1e-6; % relative tolerance

ellOptions.verbose = 1; % verbosity 1 ==> ON, 0 ==> OFF


% ODE solver parameters.
  ellOptions.time_grid          = 100;   % density of the time grid
  ellOptions.ode_solver         = 1;     % 1 ==> RK45, 2 ==> RK23, 3 ==> Adams
  ellOptions.norm_control       = 'on';  % on/off norm control in ODE solver
  % ode_solver_options - accuracy/speed of the ODE solvers used by REACH,
  %   EVOLVE and REFINE for continuous-time systems:
  %   1 (default) - accurate: RelTol = rel_tol, AbsTol = abs_tol,
  %                 NormControl = norm_control.
  %   0 (speed-up) - MATLAB default tolerances (RelTol 1e-3, AbsTol 1e-6):
  %                 up to about 20% faster, but the approximations are
  %                 accurate only to about 3e-4 (relative, along l(t)), and
  %                 EVOLVE / backward reach sets with time-varying A(t) can
  %                 deviate by up to 20-40%.
  ellOptions.ode_solver_options = 1;     % 1 - accurate (default), 0 - speed-up (see above)


% Solver for nonlinear optimization problem with nonlinear constraints:
  %        Minimize:   f(x)
  %        Subject to: g(x) <= 0, h(x) = 0.
  % Used for distance calculation.
  % nlcp_solver = 0 - use the solver that comes with Ellipsoidal Toolbox.
  % nlcp_solver = 1 - use the routines from MATLAB Optimization Toolbox.
  ellOptions.nlcp_solver = 0;


  ellOptions.plot2d_grid = 200; % grid density for plotting in 2D
  ellOptions.plot3d_grid = 200; % grid density for plotting in 3D


% YALMIP settings.
  try
    ellOptions.sdpsettings = sdpsettings('Verbose', 0, 'warning', 0, 'cachesolvers', 1);
  catch
    warning('YALMIP not found, some functionality may be not accessible.');
    ellOptions.sdpsettings = [];
  end

  cachedOptions = ellOptions;
end
ellOptions = cachedOptions;

end