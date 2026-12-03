function display(E)
%
% DISPLAY - displays the details of the ellipsoid object:
%           its center q and its shape matrix Q.
%
%
% Description:
% ------------
%
%    DISPLAY(E)  For a single ellipsoid E prints the center and the shape
%                matrix; for an array of ellipsoids prints only its size.
%
%
% See also:
% ---------
%
%    ELLIPSOID/ELLIPSOID, PARAMETERS, DIMENSION.
%

%
% Author:
% -------
%
%    Alex Kurzhanskiy <akurzhan@eecs.berkeley.edu>
%
%   Restored in version 3.0 (the file was missing although it is listed
%   in ELLIPSOID/CONTENTS and in the manual).
%

  fprintf('\n');
  disp([inputname(1) ' =']);

  [m, n] = size(E);
  if (m > 1) | (n > 1)
    fprintf('%dx%d array of ellipsoids.\n\n', m, n);
    return;
  end

  fprintf('\n');
  fprintf('Center:\n'); disp(E.center);
  fprintf('Shape Matrix:\n'); disp(E.shape);

  if isempty(E)
    fprintf('Empty ellipsoid.\n\n');
  end

  return;
