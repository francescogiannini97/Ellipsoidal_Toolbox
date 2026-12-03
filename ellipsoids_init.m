function out = ellipsoids_init(varargin)
% 
% ELLIPSOIDS_INIT - obsolete, kept only for backward compatibility.
% 
% Ellipsoidal Toolbox no longer needs to be initialized: the toolbox options
% are defined in ellOptions_fun.m (edit that file to change them) and are no
% longer stored in the global variable ellOptions. This function only issues
% a warning.
%
% OUT = ELLIPSOIDS_INIT returns the options structure (same as ellOptions_fun).
%

  warning('ELLIPSOIDS:obsolete', 'ELLIPSOIDS_INIT is no longer needed: toolbox options are defined in ellOptions_fun.m.');

  if nargout > 0
    out = ellOptions_fun();
  end

  return;
