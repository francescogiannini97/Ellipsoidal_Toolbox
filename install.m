function install(root)
%
% INSTALL - adds Ellipsoidal Toolbox 3.0 to the MATLAB path and checks the
%           external packages it uses.
%
%   install        - installs from the folder that contains this file.
%   install(root)  - installs from the folder ROOT.
%

  fprintf('Installing Ellipsoidal Toolbox version 3.0 ...\n\n');

  if nargin < 1 || isempty(root)
    root = fileparts(mfilename('fullpath'));
  end

  adddir(root);
  adddir(fullfile(root, 'auxiliary'));
  adddir(fullfile(root, 'control'));
  adddir(fullfile(root, 'control', 'auxiliary'));
  adddir(fullfile(root, 'demo'));
  adddir(fullfile(root, 'graphics'));
  adddir(fullfile(root, 'solvers'));
  adddir(fullfile(root, 'solvers', 'gradient'));

  fprintf('External packages:\n');
  check('YALMIP (required by the SDP-based functions)', exist('yalmip', 'file') > 0);
  check('SeDuMi (default SDP solver)', exist('sedumi', 'file') > 0);
  check('MPT 3 (optional: polytopes and Polyhedra)', ~isempty(which('Polyhedron')));
  fprintf('\n');

  fprintf('To make the installation permanent, run savepath (or go to ''Home'' --> ''Set Path'' and click ''Save'').\n\n');

  return;





%%%%%%%%

function adddir(directory)

  if isempty(dir(directory))
    error(['Directory ' directory ' not found!']);
  else
    addpath(directory);
  end

  return;





%%%%%%%%

function check(name, ok)

  if ok
    fprintf('  [found]    %s\n', name);
  else
    fprintf('  [MISSING]  %s\n', name);
  end

  return;
