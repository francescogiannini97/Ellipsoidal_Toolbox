function P = hyperplane2polyhedron(HA)
%
% HYPERPLANE2POLYHEDRON - converts array of hyperplanes into polyhedron
%
%
% Description:
% ------------
%
%    P = HYPERPLANE2POLYHEDRON(HA)  Given array of hyperplane objects HA, 
%                                   returns polyhedron object.
%                                   Requires Multi-Parametric Toolbox.
%
%
% Output:
% -------
%
%    P - polyhedron.
%
%
% See also:
% ---------
%
%    HYPERPLANE/HYPERPLANE, polyhedron, POLYTOPE2HYPERPLANE.
%

%
% Author:
% -------
%
%    Alex Kurzhanskiy <akurzhan@eecs.berkeley.edu>
%
%   Updated by Francesco Giannini <francescogiannini97@libero.it>
%


  if ~(isa(HA, 'hyperplane'))
    error('HYPERPLANE2POLYHEDRON: input argument must be array of hyperplanes.');
  end

  dm = dimension(HA);
  mn = min(min(dm));
  mx = max(max(dm));
  if mn ~= mx
    error('HYPERPLANE2POLYHEDRON: hyperplanes in the array must be of the same dimension.');
  end
  
  [m, n] = size(HA);
  A      = [];
  b      = [];
  for i = 1:m
    for j = 1:n
      [v, c] = parameters(HA(i, j));
      A      = [A; v'];
      b      = [b; c];
    end
  end

  P = Polyhedron(A, b);

end
