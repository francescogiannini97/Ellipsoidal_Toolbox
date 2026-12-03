function [A, b, Ae, be] = poly_hrep(P)
%
% POLY_HREP - H-representation {x : A*x <= b, Ae*x == be} of a single
%             polytope (MPT 2 / MPT 3 compatibility class) or Polyhedron (MPT 3).
%
  if isa(P, 'Polyhedron')
    A  = P.A;   b  = P.b;
    Ae = P.Ae;  be = P.be;
  elseif isa(P, 'polytope')
    [A, b] = double(P);
    Ae = zeros(0, size(A, 2));
    be = zeros(0, 1);
  else
    error('POLY_HREP: argument must be a polytope or a Polyhedron.');
  end
end
