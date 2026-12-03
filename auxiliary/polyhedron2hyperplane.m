function HA = polyhedron2hyperplane(P)
%
% POLYHEDRON2HYPERPLANE - converts given polyhedron object into the array
%                       of hyperplanes.
%
%
% Description:
% ------------
%
%    HA = POLYHEDRON2HYPERPLANE(P)  Given polyhedron object P, returns array of
%                                   hyperplane objects HA.
%                                   Requires Multi-Parametric Toolbox.
%
%
% Output:
% -------
%
%    HA - array of hyperplanes.
%
%
% See also:
% ---------
%
%    polyhedron, HYPERPLANE/HYPERPLANE, HYPERPLANE2POLYHEDRON.
%

%
% Author:
% -------
%
%    Alex Kurzhanskiy <akurzhan@eecs.berkeley.edu>
%
%   Updated by Francesco Giannini <francescogiannini97@libero.it>
%

  if ~(isa(P, 'Polyhedron'))
    error('POLYHEDRON2HYPERPLANE: input argument must be single polyhedron.');
  end
  
  A=P.A;
  b=P.b;  
  HA     = hyperplane(A', b');

end
