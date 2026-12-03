function [res, status] = isinside(E1, E2, s)
%
% ISINSIDE - checks if the intersection of ellipsoids contains the union or
%            intersection of given ellipsoids or polytopes.
%
%
% Description:
% ------------
%
% RES = ISINSIDE(E1, E2, s) Checks if the union (s = 'u') or intersection (s = 'i')
%                           of ellipsoids in E2 lies inside the intersection of
%                           ellipsoids in E1.
%                           Ellipsoids in E1 and E2 must be of the same dimension.
%                           s = 'u' (default) - union of ellipsoids in E2.
%                           s = 'i' - intersection.
%   RES = ISINSIDE(E, P, s) Checks if the union (s = 'u') or intersection (s = 'i')
%                           of polytopes in P lies inside the intersection of
%                           ellipsoids in E.
%                           Ellipsoids in E and polytopes in P must be
%                           of the same dimension.
%                           s = 'u' (default) - union of polytopes in P.
%                           s = 'i' - intersection.
%
%    To check if the union of ellipsoids E2 belongs to the intersection of
%    ellipsoids E1, it is enough to check that every ellipsoid of E2 is 
%    contained in every ellipsoid of E1.
%    Checking if the intersection of ellipsoids in E2 is inside the
%    intersection E1 (s = 'i') uses the S-procedure.
%    Write each ellipsoid E(q, Q) as {x : [x; 1]'*M*[x; 1] <= 0}, with
%           M = [Q^(-1), -Q^(-1)q; (-Q^(-1)q)', <q, Q^(-1)q> - 1].
%    First, a convex feasibility problem checks that the intersection of
%    E(q1, Q1), E(q2, Q2), ..., E(qn, Qn) is nonempty. If the solver fails
%    in this check, an error is issued. If the solver reports that the
%    intersection is empty, RES = -1: the emptiness is certified by finding
%    mu_1, ..., mu_n >= 0 such that mu_1 M1 + ... + mu_n Mn is positive
%    definite, and a warning is issued if no such certificate is found.
%    Then the ellipsoid E(q, Q) of E1, with matrix M0, contains this
%    intersection if there exist lambda_1, ..., lambda_n >= 0 such that
%                M0 - lambda_1 M1 - ... - lambda_n Mn <= 0      (LMI).
%    This semidefinite feasibility problem is solved for every ellipsoid
%    of E1, and its solution is verified numerically. This S-procedure is
%    a SUFFICIENT condition (exact when E2 contains only one ellipsoid):
%    with two or more ellipsoids in E2 it may fail even though containment
%    holds, and then RES = 0 with a warning.
%    If containment cannot be certified, a counterexample is searched,
%    first by sampling the boundaries of the ellipsoids in E2 (no solver),
%    then by maximizing <(x - q), Q^(-1)(x - q)> over the intersection
%    (QCQP, local solver): if a point of the intersection outside E(q, Q)
%    is found and verified, RES = 0; otherwise RES = 0 and a warning says
%    that containment could not be certified.
%
%    The intersection of polytopes is a polytope, which is computed
%    by the standard routine of MPT. If the vertices of this polytope
%    belong to the intersection of ellipsoids, then the polytope itself
%    belongs to this intersection.
%    Checking if the union of polytopes belongs to the intersection
%    of ellipsoids is the same as checking if its convex hull belongs 
%    to this intersection.
%
%    We use YALMIP as interface to the optimization tools.
%    (http://control.ee.ethz.ch/~joloef/yalmip.php)
%
%
% Output:
% -------
%
%    RES - result:
%           -1 - the intersection of E2 is empty (s = 'i'; for ellipsoids,
%                a warning is issued if this could not be certified);
%            0 - E2 (union or intersection) is NOT contained in E1
%                (for ellipsoids with s = 'i': counterexample found),
%                or, for ellipsoids with s = 'i', containment could not
%                be certified (a warning is issued in this case);
%            1 - E2 (union or intersection) is contained in E1
%                (for ellipsoids with s = 'i': certified by the S-procedure).
%    S   - (optional) status variable returned by YALMIP.
%
%
% See also:
% ---------
%
%    ELLIPSOID/ELLIPSOID, INTERSECT, ISINTERNAL,
%    POLYTOPE/POLYTOPE.
%

%
% Author:
% -------
%
%    Alex Kurzhanskiy <akurzhan@eecs.berkeley.edu>
%
%   Updated by Francesco Giannini <francescogiannini97@libero.it>
%

  ellOptions=ellOptions_fun();

  if ~(isa(E1, 'ellipsoid'))
    error('ISINSIDE: first input argument must be ellipsoid.');
  end

  if ~(isa(E2, 'ellipsoid')) & ~(isa(E2, 'polytope')) & ~(isa(E2, 'Polyhedron'))
    error('ISINSIDE: second input arguments must be ellipsoids or polytope.');
  end

  if (nargin < 3) | ~(ischar(s))
    s = 'u';
  end

  status = [];

  if isa(E2, 'polytope') 
    [m, n] = size(E2);
    if s == 'i'
      PP = E2(1);
      for j = 1:n
        PP = PP & E2(j);
      end
      X = extreme(PP);
    else
      X = [];
      for j = 1:n
        X = [X; extreme(E2(j))];
      end
    end
    if isempty(X)
      res = -1;
    else
      res = min(isinternal(E1, X', 'i'));
    end

    if nargout < 2
      clear status;
    end

    return;
  end

  if isa(E2, 'Polyhedron')
    [m, n] = size(E2);
    if s == 'i'
      PP = E2(1);
      for j = 1:numel(E2)
        PP = PP & E2(j);
      end
      if ~PP.isBounded()
        error('ISINSIDE: Polyhedron must be bounded.');
      end
      X = PP.V;
    else
      X = [];
      for j = 1:numel(E2)
        if ~E2(j).isBounded()
          error('ISINSIDE: Polyhedron must be bounded.');
        end
        X = [X; E2(j).V];
      end
    end
    if isempty(X)
      res = -1;
    else
      res = min(isinternal(E1, X', 'i'));
    end

    if nargout < 2
      clear status;
    end

    return;
  end

  if s == 'u'
    [m, n] = size(E1);
    res    = 1;
    for i = 1:m
      for j = 1:n
        if min(min(contains(E1(i, j), E2))) < 1
          res = 0;
          if nargout < 2
            clear status;
          end
          return;
        end
      end
    end
  elseif min(size(E2) == [1 1]) == 1
    res = 1;
    if min(min(contains(E1, E2))) < 1
      res = 0;
    end
  else
    dims = dimension(E1);
    m    = min(min(dims));
    n    = max(max(dims));
    dims = dimension(E2);
    k    = min(min(dims));
    l    = max(max(dims));
    if (m ~= n) | (k ~= l) | (k ~= m)
      error('ISINSIDE: ellipsoids must be of the same dimension.');
    end
    if ellOptions.verbose > 0
      fprintf('Invoking YALMIP...\n');
    end
    nd     = k;
    [k, l] = size(E2);
    K      = k * l;
    MM     = cell(1, K);
    qq     = cell(1, K);
    QQ     = cell(1, K);
    for kk = 1:K
      [MM{kk}, qq{kk}, QQ{kk}] = l_homogeneous(E2(kk));
    end

    % Nonemptiness of the intersection of E2: convex feasibility problem.
    x = sdpvar(nd, 1);
    F = [];
    for kk = 1:K
      q = qq{kk};
      Q = QQ{kk};
      F = [F x'*Q*x + 2*(-Q*q)'*x + (q'*Q*q - 1) <= 0];
    end
    status = optimize(F, [], ellOptions.sdpsettings);
    if status.problem == 1
      % The solver reports an empty intersection: look for a certificate,
      % mu >= 0 with sum(mu) = 1 and sum_k mu_k M_k positive definite.
      mu = sdpvar(K, 1);
      t  = sdpvar(1, 1);
      Sm = -t*eye(nd + 1);
      for kk = 1:K
        Sm = Sm + mu(kk)*MM{kk};
      end
      F  = [Sm >= 0, mu >= 0, sum(mu) == 1];
      optimize(F, -t, ellOptions.sdpsettings);
      mv = double(mu);
      ok = all(isfinite(mv)) && all(mv >= -ellOptions.abs_tol);
      if ok
        Sv = zeros(nd + 1, nd + 1);
        for kk = 1:K
          Sv = Sv + max(mv(kk), 0)*MM{kk};
        end
        Sv = 0.5*(Sv + Sv');
        ok = min(eig(Sv)) > ellOptions.abs_tol;
      end
      if ~ok
        warning('ISINSIDE:emptyNotCertified', ['ISINSIDE: the solver reports ' ...
          'that the intersection of E2 is empty, but this could not be ' ...
          'independently certified.']);
      end
      res = -1;
      if nargout < 2
        clear status;
      end
      return;
    end
    ok = 0;
    if status.problem == 0
      xv = double(x);
      ok = all(isfinite(xv)) && ...
           (max(l_qvalues(MM, xv)) <= ellOptions.abs_tol);
    end
    if ~ok
      error('ISINSIDE: solver failed while checking that the intersection is nonempty (%s).', ...
            yalmiperror(status.problem));
    end

    % S-procedure for every ellipsoid of E1, verified a posteriori.
    [m, n] = size(E1);
    res    = 1;
    for i = 1:m
      for j = 1:n
        M0  = l_homogeneous(E1(i, j));
        lam = sdpvar(K, 1);
        S   = M0;
        for kk = 1:K
          S = S - lam(kk)*MM{kk};
        end
        F      = [S <= 0, lam >= 0];
        status = optimize(F, [], ellOptions.sdpsettings);
        lv     = double(lam);
        ok     = (status.problem == 0) && all(isfinite(lv)) && ...
                 all(lv >= -ellOptions.abs_tol);
        if ok
          Sv = M0;
          for kk = 1:K
            Sv = Sv - max(lv(kk), 0)*MM{kk};
          end
          Sv = 0.5*(Sv + Sv');
          ok = max(eig(Sv)) <= ellOptions.abs_tol*max(1, norm(M0));
        end
        if ~ok
          % Not certified: look for a counterexample, first by sampling the
          % boundaries of the ellipsoids in E2 (no solver), then with QCQP
          % (local solver).
          [xc, fw] = l_boundary_witness(E2, MM, M0, ellOptions.abs_tol);
          cex = (fw > ellOptions.abs_tol) && all(isfinite(xc)) && ...
                (max(l_qvalues(MM, xc)) <= ellOptions.abs_tol) && ...
                (l_qvalues({M0}, xc) > ellOptions.abs_tol);
          if ~cex
            [~, status, xc] = qcqp(E2, E1(i, j));
            cex = all(isfinite(xc)) && ...
                  (max(l_qvalues(MM, xc)) <= ellOptions.abs_tol) && ...
                  (l_qvalues({M0}, xc) > ellOptions.abs_tol);
          end
          res = 0;
          if cex
            if ellOptions.verbose > 0
              fprintf('ISINSIDE: point of the intersection outside E1(%d, %d): x = [%s]\n', ...
                      i, j, num2str(xc', '%g '));
            end
          else
            warning('ISINSIDE:inconclusive', ['ISINSIDE: containment of the ' ...
              'intersection could not be certified (S-procedure) nor disproved ' ...
              '(no counterexample found). Returning 0 = not certified.']);
          end
          if nargout < 2
            clear status;
          end
          return;
        end
      end
    end
  end

  if nargout < 2
    clear status;
  end

end





%%%%%%%%

function [res, status, xv] = qcqp(EA, E)
%
% QCQP - formulate quadratically constrained quadratic programming problem
%        and invoke external solver.
%

  ellOptions=ellOptions_fun();

  [q, Q] = parameters(E(1, 1));
  if size(Q, 2) > rank(Q)
    if ellOptions.verbose > 0
      fprintf('QCQP: Warning! Degenerate ellipsoid.\n');
      fprintf('      Regularizing...\n');
    end
    Q = regularize(Q);
  end
  Q = ell_inv(Q);
  Q = 0.5*(Q + Q');

  % YALMIP
  x         = sdpvar(length(Q), 1);
  objective = x'*Q*x + 2*(-Q*q)'*x + (q'*Q*q - 1);
  F         = [];
  
  [m, n] = size(EA);
  for i = 1:m
    for j = 1:n
      [q, Q] = parameters(EA(i, j));
      if size(Q, 2) > rank(Q)
        Q = regularize(Q);
      end
      Q = ell_inv(Q);
      Q = 0.5*(Q + Q');

      % YALMIP
      F = [F x'*Q*x + 2*(-Q*q)'*x + (q'*Q*q - 1) <= 0];
    end
  end

  % YALMIP 
  status = optimize(F, -objective, ellOptions.sdpsettings);
  xv     = double(x);
  
  if status.problem ~= 0
    % problem is infeasible, or global minimum cannot be found
    res = -1;
    return;
  end

  if double(objective) < ellOptions.abs_tol
    res = 1;
  else
    res = 0;
  end
end





%%%%%%%%

function [M, q, Qi] = l_homogeneous(E)
%
% L_HOMOGENEOUS - matrix M such that  x in E  <=>  [x; 1]'*M*[x; 1] <= 0
%                 (same regularization and inversion as QCQP).
%

  [q, Q] = parameters(E);
  if size(Q, 2) > rank(Q)
    Q = regularize(Q);
  end
  Qi = ell_inv(Q);
  Qi = 0.5*(Qi + Qi');
  M  = [Qi, -Qi*q; (-Qi*q)', q'*Qi*q - 1];
end





%%%%%%%%

function v = l_qvalues(MM, x)
%
% L_QVALUES - values [x; 1]'*M*[x; 1] for every matrix M in the cell array MM.
%

  v = zeros(1, numel(MM));
  for k = 1:numel(MM)
    v(k) = [x; 1]'*MM{k}*[x; 1];
  end
end





%%%%%%%%

function [xw, fw] = l_boundary_witness(E2, Mk, M0, tol)
%
% L_BOUNDARY_WITNESS - samples the boundaries of the ellipsoids in E2, keeps
%                      the points lying in all of them, and returns the one
%                      that maximizes the quadratic form of the container.
%                      (The maximum of a convex quadratic over the
%                      intersection is attained on the boundary of some E2(k).)
%
  n  = size(M0, 1) - 1;
  if n == 2
    phi = linspace(0, 2*pi, 721);  phi(end) = [];
    L   = [cos(phi); sin(phi)];
  elseif n == 3
    [th, ph] = meshgrid(linspace(0, pi, 61), linspace(0, 2*pi, 121));
    L = [sin(th(:))'.*cos(ph(:))'; sin(th(:))'.*sin(ph(:))'; cos(th(:))'];
  else
    st = rng;  rng(0);
    L  = randn(n, 4000);
    rng(st);
  end
  X = [];
  for k = 1:numel(E2)
    [q, Q] = parameters(E2(k));
    v  = sqrt(max(sum(L .* (Q*L), 1), 0));
    ok = v > 0;
    X  = [X, q + (Q*L(:, ok)) ./ v(ok)];
  end
  xw = [];  fw = -Inf;
  if isempty(X)
    return;
  end
  Xh = [X; ones(1, size(X, 2))];
  inall = true(1, size(X, 2));
  for k = 1:numel(Mk)
    inall = inall & (sum(Xh .* (Mk{k}*Xh), 1) <= tol);
  end
  if ~any(inall)
    return;
  end
  f0 = sum(Xh(:, inall) .* (M0*Xh(:, inall)), 1);
  [fw, idx] = max(f0);
  Xin = X(:, inall);
  xw  = Xin(:, idx);
end