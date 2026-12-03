function [d, status] = distance(E, X, flag)
%
% DISTANCE - computes distance from the given ellipsoid to the specified object:
%            vector, ellipsoid, hyperplane or polytope.
%
%
% Description:
% ------------
%
%      D = DISTANCE(E, Y)  Given array of ellipsoids E and array of vectors defined
%                          by matrix Y (vectors are columns of Y), so that number
%                          of ellipsoids in E is the same as number of vectors in Y,
%                          or, alternatively, E being single ellipsoid or Y being
%                          single vector, compute the distance from ellipsoids in E
%                          to vectors in Y.
%                          For vectors, the distance is computed in closed form
%                          (no optimization) and S is empty.
%    D = DISTANCE(E1, E2)  Given two ellipsoidal arrays of the same size, E1 and E2,
%                          or, alternatively, E1 or E2 being single ellipsoid,
%                          compute the distance pairwise.
%      D = DISTANCE(E, H)  Given array of ellipsoids E, and array of hyperplanes H
%                          of the same size, or, alternatively, E being single
%                          ellipsoid or H - single hyperplane structure, 
%                          compute the distance from ellipsoids to hyperplanes pairwise.
%      D = DISTANCE(E, P)  Given array of ellipsoids E, and array of polytopes P
%                          of the same size, or, alternatively, E being single
%                          ellipsoid or P - single polytope object, 
%                          compute the distance from ellipsoids to polytopes pairwise.
%                          P can also be an array of Polyhedron objects (MPT 3),
%                          also unbounded and with equality constraints.
%                          Requires Multi-Parametric Toolbox.
%   D = DISTANCE(E, X, F)  Optional parameter F, if set to 1, indicates that
%                          the distance should be computed in the metric
%                          of ellipsoids in E. By default (F = 0), the distance
%                          is computed in Euclidean metric.
%                          For vectors with F = 1, the ellipsoids in E must be
%                          nondegenerate.
%
%    Negative distance value means
%      for ellipsoid and vector: vector belongs to the ellipsoid,
%      for ellipsoid and hyperplane: ellipsoid intersects the hyperplane.
%    Zero distance value means
%      for ellipsoid and vector: vector is a boundary point of the ellipsoid,
%      for ellipsoid and hyperplane: ellipsoid touches the hyperplane.
%
%    Distance between ellipsoid E and ellipsoid or polytope X is the optimal value
%    of the following problem:
%                               min |x - y|
%                  subject to:  x belongs to E, y belongs to X.
%    Zero distance means that intersection of E and X is nonempty.
%
%
% Output:
% -------
%
%    D - array of distances. 
%    S - (optional) status variable returned by YALMIP
%        (empty for vectors).
%
%
% See also:
% ---------
%
%    ELLIPSOID/ELLIPSOID, ISINSIDE, ISINTERNAL, INTERSECT,
%    HYPERPLANE/HYPERPLANE,
%    POLYTOPE/POLYTOPE.
%

%
% Author:
% -------
%
%    Alex Kurzhanskiy <akurzhan@eecs.berkeley.edu>
%
%
%   Updated by Francesco Giannini <francescogiannini97@libero.it>
%

  if nargin < 3
    flag = 0;
  end

  if ~(isa(E, 'ellipsoid'))
    error('DISTANCE: first argument must be ellipsoid or array of ellipsoids.');
  end


  if isa(X, 'double')
    [d, status] = l_pointdist(E, X, flag);
    if nargout < 2
      clear status;
    end
    return;
  end

  if isa(X, 'ellipsoid')
    [d, status] = l_elldist(E, X, flag);
    if nargout < 2
      clear status;
    end
    return;
  end

  if isa(X, 'hyperplane')
    [d, status] = l_hpdist(E, X, flag);
    if nargout < 2
      clear status;
    end
    return;
  end
  
  if isa(X, 'polytope') || isa(X, 'Polyhedron')
    if isa(X, 'Polyhedron')
      for i = 1:numel(X)
        if ~X(i).isBounded()
          error('DISTANCE: Polyhedron must be bounded (use HYPERPLANE for halfspaces).');
        end
      end
    end
    [d, status] = l_polydist(E, X, flag);
    if nargout < 2
      clear status;
    end
    return;
  end

  error('DISTANCE: second argument must be array of vectors, ellipsoids, hyperplanes, polytopes or Polyhedra.');

end




%%%%%%%%
  
function [d, status] = l_pointdist(E, X, flag)
%
% L_POINTDIST - distance from ellipsoid to vector.
%
ellOptions=ellOptions_fun();

  [m, n] = size(E);
  [k, l] = size(X);
  t      = m * n;
  if (t > 1) & (l > 1) & (t ~= l)
    error('DISTANCE: number of ellipsoids does not match the number of vectors.');
  end

  dims = dimension(E);
  mn   = min(min(dims));
  mx   = max(max(dims));
  if mn ~= mx
    error('DISTANCE: ellipsoids must be of the same dimension.')
  end
  if mx ~= k
    error('DISTANCE: dimensions of ellipsoid an vector do not match.');
  end

  if ellOptions.verbose > 0
    if (t > 1) | (l > 1)
      fprintf('Computing %d ellipsoid-to-vector distances...\n', max([t l]));
    else
      fprintf('Computing ellipsoid-to-vector distance...\n');
    end
  end

  d      = [];
  status = [];
  if (t > 1) & (t == l)
    for i = 1:m
      dd  = [];
      for j = 1:n
        y      = X(:, (j - 1)*m + i); % vector paired with E(i, j) (column-major order)
        [q, Q] = double(E(i, j));
        dst = l_pointdist_exact(q, Q, y, flag);
        if abs(dst) <= ellOptions.abs_tol
          dst = 0;
        end
        dd  = [dd dst];
      end
      d      = [d; dd];
    end
  elseif (t > 1)
    for i = 1:m
      dd  = [];
      for j = 1:n
        y      = X;
        [q, Q] = double(E(i, j));
        dst = l_pointdist_exact(q, Q, y, flag);
        if abs(dst) <= ellOptions.abs_tol
          dst = 0;
        end
        dd  = [dd dst];
      end
      d      = [d; dd];
    end
  else
    for i = 1:l
      y      = X(:, i);
      [q, Q] = double(E);
      dst = l_pointdist_exact(q, Q, y, flag);
      if abs(dst) <= ellOptions.abs_tol
        dst = 0;
      end


      d      = [d dst];
    end
  end

end





%%%%%%%%

function [d, status] = l_elldist(E, X, flag)
%
% L_ELLDIST - distance from ellipsoid to ellipsoid.
%

  ellOptions=ellOptions_fun();

  [m, n] = size(E);
  [k, l] = size(X);
  t1     = m * n;
  t2     = k * l;
  if (t1 > 1) & (t2 > 1) & ((m ~= k) | (n ~= l))
    error('DISTANCE: sizes of ellipsoidal arrays do not match.');
  end

  dims1 = dimension(E);
  dims2 = dimension(X);
  mn1   = min(min(dims1));
  mn2   = min(min(dims2));
  mx1   = max(max(dims1));
  mx2   = max(max(dims2));
  if (mn1 ~= mx1) | (mn2 ~= mx2) | (mn1 ~= mn2)
    error('DISTANCE: ellipsoids must be of the same dimension.');
  end

  if ellOptions.verbose > 0
    if (t1 > 1) | (t2 > 1)
      fprintf('Computing %d ellipsoid-to-ellipsoid distances...\n', max([t1 t2]));
    else
      fprintf('Computing ellipsoid-to-ellipsoid distance...\n');
    end
    fprintf('Invoking YALMIP...\n');
  end

  d      = [];
  status = [];
  if (t1 > 1) & (t2 > 1)
    for i = 1:m
      dd  = [];
      sts = [];
      for j = 1:n
        [q, Q] = double(E(i, j));
        [r, R] = double(X(i, j));
        Qi     = ell_inv(Q);
        Qi     = 0.5*(Qi + Qi');
        Ri     = ell_inv(R);
        Ri     = 0.5*(Ri + Ri');
        o      = struct('yalmiptime', [], 'solvertime', [], 'info', [], 'problem', [], 'dimacs', []);
        x      = sdpvar(mx1, 1);
        y      = sdpvar(mx1, 1);
        if flag
          f = (x - y)'*Qi*(x - y);
        else
          f = (x - y)'*(x - y);
        end
        C   = x'*Qi*x + 2*(-Qi*q)'*x + (q'*Qi*q - 1) <= 0;
        C   = [C , y'*Ri*y + 2*(-Ri*r)'*y + (r'*Ri*r - 1) <= 0];
        o   = optimize(C, f, ellOptions.sdpsettings);
        dst = double(f);
        if dst < ellOptions.abs_tol
          dst = 0;
        end
        dst = sqrt(dst);
        dd  = [dd dst];
	sts = [sts o];
      end
      d      = [d; dd];
      status = [status sts];
    end
  elseif (t1 > 1)
    for i = 1:m
      dd  = [];
      sts = [];
      for j = 1:n
        [q, Q] = double(E(i, j));
        [r, R] = double(X);
        Qi     = ell_inv(Q);
        Qi     = 0.5*(Qi + Qi');
        Ri     = ell_inv(R);
        Ri     = 0.5*(Ri + Ri');
        o      = struct('yalmiptime', [], 'solvertime', [], 'info', [], 'problem', [], 'dimacs', []);
        x      = sdpvar(mx1, 1);
        y      = sdpvar(mx1, 1);
        if flag
          f = (x - y)'*Qi*(x - y);
        else
          f = (x - y)'*(x - y);
        end
        C   = x'*Qi*x + 2*(-Qi*q)'*x + (q'*Qi*q - 1) <= 0;
        C   = [C , y'*Ri*y + 2*(-Ri*r)'*y + (r'*Ri*r - 1) <= 0];
        o   = optimize(C, f, ellOptions.sdpsettings);
        dst = double(f);
        if dst < ellOptions.abs_tol
          dst = 0;
        end
        dst = sqrt(dst);
        dd  = [dd dst];
	sts = [sts o];
      end
      d      = [d; dd];
      status = [status sts];
    end
  else
    for i = 1:k
      dd  = [];
      sts = [];
      for j = 1:l
        [q, Q] = double(E);
        [r, R] = double(X(i, j));
        Qi     = ell_inv(Q);
        Qi     = 0.5*(Qi + Qi');
        Ri     = ell_inv(R);
        Ri     = 0.5*(Ri + Ri');
        o      = struct('yalmiptime', [], 'solvertime', [], 'info', [], 'problem', [], 'dimacs', []);
        x      = sdpvar(mx1, 1);
        y      = sdpvar(mx1, 1);
        if flag
          f = (x - y)'*Qi*(x - y);
        else
          f = (x - y)'*(x - y);
        end
        C   = x'*Qi*x + 2*(-Qi*q)'*x + (q'*Qi*q - 1) <= 0;
        C   = [C, y'*Ri*y + 2*(-Ri*r)'*y + (r'*Ri*r - 1) <= 0];
        o   = optimize(C, f, ellOptions.sdpsettings);
        dst = double(f);
        if dst < ellOptions.abs_tol
          dst = 0;
        end
        dst = sqrt(dst);
        dd  = [dd dst];
	sts = [sts o];
      end
      d      = [d; dd];
      status = [status sts];
    end
  end

end





%%%%%%%%

function [d, status] = l_hpdist(E, X, flag)
%
% L_HPDIST - distance from ellipsoid to hyperplane.
%

  ellOptions=ellOptions_fun();

  [m, n] = size(E);
  [k, l] = size(X);
  t1     = m * n;
  t2     = k * l;
  if (t1 > 1) & (t2 > 1) & ((m ~= k) | (n ~= l))
    error('DISTANCE: sizes of ellipsoidal and hyperplane arrays do not match.');
  end

  dims1 = dimension(E);
  dims2 = dimension(X);
  mn1   = min(min(dims1));
  mn2   = min(min(dims2));
  mx1   = max(max(dims1));
  mx2   = max(max(dims2));
  if (mn1 ~= mx1)
    error('DISTANCE: ellipsoids must be of the same dimension.');
  end
  if (mn2 ~= mx2)
    error('DISTANCE: hyperplanes must be of the same dimension.');
  end

  if ellOptions.verbose > 0
    if (t1 > 1) | (t2 > 1)
      fprintf('Computing %d ellipsoid-to-hyperplane distances...\n', max([t1 t2]));
    else
      fprintf('Computing ellipsoid-to-hyperplane distance...\n');
    end
  end

  d = [];
  if (t1 > 1) & (t2 > 1)
    for i = 1:m
      dd = [];
      for j = 1:n
        [v, c] = parameters(X(i, j));
        if c < 0
          c = -c;
          v = -v;
        end
        if flag
          sr = sqrt(v' * (E(i, j).shape) * v);
	else
          sr = sqrt(v' * v);
	end
        if (v' * E(i, j).center) < c
          d1 = (c - rho(E(i, j), v))/sr;
        else
          d1 = (-c - rho(E(i, j), -v))/sr;
        end
        dd = [dd d1];
      end
      d = [d; dd];
    end
  elseif (t1 > 1)
    [v, c] = parameters(X);
    if c < 0
      c = -c;
      v = -v;
    end
    for i = 1:m
      dd = [];
      for j = 1:n
        if flag
          sr = sqrt(v' * (E(i, j).shape) * v);
	else
          sr = sqrt(v' * v);
	end
        if (v' * E(i, j).center) < c
          d1 = (c - rho(E(i, j), v))/sr;
        else
          d1 = (-c - rho(E(i, j), -v))/sr;
        end
        dd = [dd d1];
      end
      d = [d; dd];
    end
  else
    for i = 1:k
      dd = [];
      for j = 1:l
        [v, c] = parameters(X(i, j));
        if c < 0
          c = -c;
          v = -v;
        end
        if flag
          sr = sqrt(v' * (E.shape) * v);
	else
          sr = sqrt(v' * v);
	end
        if (v' * E.center) < c
          d1 = (c - rho(E, v))/sr;
        else
          d1 = (-c - rho(E, -v))/sr;
        end
        dd = [dd d1];
      end
      d = [d; dd];
    end
  end

  status = [];

end





%%%%%%%%

function [d, status] = l_polydist(E, X, flag)
%
% L_POLYDIST - distance from ellipsoid to polytope.
%

  ellOptions=ellOptions_fun();

  [m, n] = size(E);
  [k, l] = size(X);
  t1     = m * n;
  t2     = k * l;
  if (t1 > 1) & (t2 > 1) & ((m ~= k) | (n ~= l))
    error('DISTANCE: sizes of ellipsoidal and polytope arrays do not match.');
  end

  dims1 = dimension(E);
  dims2 = [];
  for i = 1:k;
    dd = [];
    for j = 1:l
      dd = [dd size(poly_hrep(X((j - 1)*k + i)), 2)];
    end
    dims2 = [dims2; dd];
  end
  mn1   = min(min(dims1));
  mn2   = min(min(dims2));
  mx1   = max(max(dims1));
  mx2   = max(max(dims2));
  if (mn1 ~= mx1)
    error('DISTANCE: ellipsoids must be of the same dimension.');
  end
  if (mn2 ~= mx2)
    error('DISTANCE: polytopes must be of the same dimension.');
  end

  if ellOptions.verbose > 0
    if (t1 > 1) | (t2 > 1)
      fprintf('Computing %d ellipsoid-to-polytope distances...\n', max([t1 t2]));
    else
      fprintf('Computing ellipsoid-to-polytope distance...\n');
    end
    fprintf('Invoking YALMIP...\n');
  end

  d      = [];
  status = [];
  if (t1 > 1) & (t2 > 1)
    for i = 1:m
      dd  = [];
      sts = [];
      for j = 1:n
        [q, Q] = parameters(E(i, j));
        %[A, b] = double(X(i, j));
        [A, b, Ae, be] = poly_hrep(X((j - 1)*m + i));
        if size(Q, 2) > rank(Q)
          Q = regularize(Q);
        end
        Q  = ell_inv(Q);
        Q  = 0.5*(Q + Q');
        x  = sdpvar(mx1, 1);
        y  = sdpvar(mx1, 1);
        if flag
          f  = (y - x)'*Q*(y - x);
        else
          f  = (y - x)'*(y - x);
        end
        C  = x'*Q*x + 2*(-Q*q)'*x + (q'*Q*q - 1) <= 0;
        C  = [C, A*y - b <= 0];
        if ~isempty(Ae), C = [C, Ae*y == be]; end
        o  = optimize(C, f, ellOptions.sdpsettings);
        if o.problem ~= 0
          error('DISTANCE: solver failed (%s).', yalmiperror(o.problem));
        end
        d1 = double(f);
        if d1 < ellOptions.abs_tol
          d1 = 0;
        end
        d1  = sqrt(d1);
        dd  = [dd d1];
	sts = [sts o];
      end
      d      = [d; dd];
      status = [status sts];
    end
  elseif (t1 > 1)
    [A, b, Ae, be] = poly_hrep(X);
    for i = 1:m
      dd  = [];
      sts = [];
      for j = 1:n
        [q, Q] = parameters(E(i, j));
        if size(Q, 2) > rank(Q)
          Q = regularize(Q);
        end
        Q  = ell_inv(Q);
        Q  = 0.5*(Q + Q');
        x  = sdpvar(mx1, 1);
        y  = sdpvar(mx1, 1);
        if flag
          f  = (y - x)'*Q*(y - x);
        else
          f  = (y - x)'*(y - x);
        end
        C  = x'*Q*x + 2*(-Q*q)'*x + (q'*Q*q - 1) <= 0;
        C  = [C , A*y - b <= 0];
        if ~isempty(Ae), C = [C, Ae*y == be]; end
        o  = optimize(C, f, ellOptions.sdpsettings);
        if o.problem ~= 0
          error('DISTANCE: solver failed (%s).', yalmiperror(o.problem));
        end
        d1 = double(f);
        if d1 < ellOptions.abs_tol
          d1 = 0;
        end
        d1  = sqrt(d1);
        dd  = [dd d1];
	sts = [sts o];
      end
      d      = [d; dd];
      status = [status sts];
    end
  else
    [q, Q] = parameters(E);
    if size(Q, 2) > rank(Q)
      Q = regularize(Q);
    end
    Q = ell_inv(Q);
    Q = 0.5*(Q + Q');
    for i = 1:k
      dd  = [];
      sts = [];
      for j = 1:l
        %[A, b] = double(X(i, j));
        [A, b, Ae, be] = poly_hrep(X((j - 1)*k + i));
        x  = sdpvar(mx1, 1);
        y  = sdpvar(mx1, 1);
        if flag
          f  = (y - x)'*Q*(y - x);
        else
          f  = (y - x)'*(y - x);
        end
        C  = x'*Q*x + 2*(-Q*q)'*x + (q'*Q*q - 1) <= 0;
        C  = [C , A*y - b <= 0];
        if ~isempty(Ae), C = [C, Ae*y == be]; end
        o  = optimize(C, f, ellOptions.sdpsettings);
        if o.problem ~= 0
          error('DISTANCE: solver failed (%s).', yalmiperror(o.problem));
        end
        d1 = double(f);
        if d1 < ellOptions.abs_tol
          d1 = 0;
        end
        d1  = sqrt(d1);
        dd  = [dd d1];
	sts = [sts o];
      end
      d      = [d; dd];
      status = [status sts];
    end
  end

end





%%%%%%%%

function d = l_pointdist_exact(q, Q, y, flag)
%
% L_POINTDIST_EXACT - signed distance from point y to ellipsoid E(q, Q),
%                     in closed form (negative if y is an interior point).
%                     flag = 1: metric of E (nondegenerate E only).
%
  Q       = 0.5*(Q + Q');
  [U, D]  = eig(Q);
  a2      = max(diag(D), 0);
  z       = U' * (y - q);
  tol     = numel(a2) * eps(max(a2));
  nz      = a2 > tol;
  if flag
    if ~all(nz)
      error('DISTANCE: flag = 1 requires a nondegenerate ellipsoid.');
    end
    d = sqrt(sum(z.^2 ./ a2)) - 1;
    return;
  end
  dperp2 = sum(z(~nz).^2);     % squared distance to the affine hull of E
  a2     = a2(nz);
  z      = z(nz);
  if isempty(a2)               % E is a single point
    d = sqrt(dperp2);
    return;
  end
  s = sum(z.^2 ./ a2);
  if all(nz)                   % nondegenerate ellipsoid
    if s > 1
      d = l_bnddist(a2, z, s);
    else
      d = -l_bnddist(a2, z, s);
    end
  else                         % degenerate: no interior points in R^n
    if s > 1
      d = sqrt(dperp2 + l_bnddist(a2, z, s)^2);
    else
      d = sqrt(dperp2);
    end
  end
end

function r = l_bnddist(a2, z, s)
%
% L_BNDDIST - Euclidean distance from z to the boundary of the
%             nondegenerate ellipsoid {w : sum(w.^2 ./ a2) <= 1};
%             s = sum(z.^2 ./ a2).
%
  if s == 1
    r = 0;
    return;
  end
  g    = @(mu) sum(a2 .* z.^2 ./ (a2 - mu).^2);
  amin = min(a2);
  if s > 1                                   % exterior point: mu < 0
    lo = amin - 2*sqrt(sum(a2 .* z.^2)) - 1;  % g(lo) <= 1/4
    hi = 0;
  else                                       % interior point: 0 < mu < amin
    lo = 0;
    hi = amin * (1 - 1e-12);
    if g(hi) < 1
      % g stays below 1 up to amin (z has no component along the
      % smallest axes): mu = amin, the smallest axes fill the constraint.
      M     = a2 <= amin * (1 + 1e-10);
      w     = zeros(size(z));
      w(~M) = a2(~M) .* z(~M) ./ (a2(~M) - amin);
      rest  = max(1 - sum(w(~M).^2 ./ a2(~M)), 0);
      zM    = z(M);
      if norm(zM) > 0
        e = zM / norm(zM);
      else
        e = zeros(size(zM));
        e(1) = 1;
      end
      w(M) = sqrt(amin * rest) * e;
      r    = norm(w - z);
      return;
    end
  end
  for k = 1:500
    mu = 0.5*(lo + hi);
    if g(mu) > 1
      hi = mu;
    else
      lo = mu;
    end
    if (hi - lo) <= eps(max(1, abs(mu)))
      break;
    end
  end
  mu = 0.5*(lo + hi);
  w  = a2 .* z ./ (a2 - mu);
  r  = norm(w - z);
end
