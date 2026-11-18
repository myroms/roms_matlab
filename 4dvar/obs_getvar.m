function [S]=obs_getvar(ncfile, stateVar, varargin)

%
% OBS_GETVAR:  Gets a state variable data from ROMS legacy 4D-Var file
%
% [S]=obs_read(ncfile)
%
% This function extracts requested state variable data from a ROMS
% 4D-Var observation file or structure. The requested variable data
% is packed into output structure, S.
%
% On Input:
%
%    ncfile       4D-Var Observations NetCDF file name (string)
%              or observation structure (strct)
%
%    stateVar     State variable to extract (string)
%                   (SSH, SST, SSS, u, v, temp, salt)
%
%    N            Number of vertical levels (Optional)
%
% On Output:
%
%    S            Observations data (structure array):
%
%                 S.ncfile       NetCDF file name (string)
%                 S.stateVar     state variable (string)
%                 S.provenance   observation origin
%                 S.time         time for each observation
%                 S.lon          longitude of observation
%                 S.lat          latitude of observation
%                 S.depth        depth of observation
%                 S.Xgrid        observation fractional x-grid location
%                 S.Ygrid        observation fractional y-grid location
%                 S.Zgrid        observation fractional z-grid location
%                 S.error        observation error
%                 S.value        observation value
%                 S.hofx         NLM H(x) values for each outer loop
%                 S.hofx_initial NLM background H(x) values
%                 S.hofx_final   NLM analysis H(x) values
%

% git $Id$
%=========================================================================%
%  Copyright (c) 2002-2026 The ROMS Group                                 %
%    Licensed under a MIT/X style license                                 %
%    See License_ROMS.md                            Hernan G. Arango      %
%=========================================================================%

% Initialize.

S = [];
N = [];
str_datenum = [];
end_datenum = [];

if (isstruct(ncfile))
  Obs = ncfile;
else
  Obs = obs_read(ncfile);
end

switch numel(varargin)
  case 0
    if isfield(Obs, 'Zgrid')
      N = max(Obs.Zgrid);
    end
  case 1
    N = varargin{1};
end

S.ncfile         = Obs.ncfile;
S.stateVar       = stateVar;
S.reference_time = Obs.reference_time;
S.reference_date = Obs.reference_date;
S.time_units     = Obs.time_units;
if isfield(Obs, 'str_date')
  S.str_date     = Obs.str_date;
  str_datenum    = datenum(S.str_date);
else
  str_datenum    = fix(Obs.reference_time + Obs.time(1));
  S.str_date     = datestr(str_datenum, 'yyyy-mm-dd HH:MM:SS');
end
if isfield(Obs, 'end_date')
  S.end_date     = Obs.end_date;
  end_datenum    = datenum(S.end_date);
end
S.Nobs           = [];
S.N              = N;

%--------------------------------------------------------------------------
% Inquire observation structure about type meassurent types.
%--------------------------------------------------------------------------

% Get switches for observations for state variables.

types = unique(Obs.type);

%  Extract requested state variable.

vindex = [];

switch (upper(stateVar))
  case 'SSH'
    got_var = any(types == 1);
    vindex  = find(Obs.type == 1);
  case 'U'
    got_var = any(types == 4);
    vindex  = find(Obs.type == 4);
  case 'V'
    got_var = any(types == 5);
    vindex  = find(Obs.type == 5);
  case 'SST'
    got_var = any(types == 6);
    vindex = find(Obs.type == 6 & Obs.Zgrid == S.N);
  case 'TEMP'
    got_var = any(types == 6);
    vindex = find(Obs.type == 6 & Obs.Zgrid ~= S.N);
  case 'SSS'
    got_var = any(types == 7);
    vindex = find(Obs.type == 7 & Obs.Zgrid == S.N);
  case 'SALT'
    got_var = any(types == 7);
    vindex = find(Obs.type == 7 & Obs.Zgrid ~= S.N);
  otherwise
    error(['obs_getvar: Cannot find stateVar = ', stateVar]);
end

if (got_var && ~isempty(vindex))
  if isfield(Obs, 'provenance')
    S.provenance = Obs.provenance(vindex);
  end
  if isfield(Obs, 'time')
    S.time = Obs.time(vindex);
    if ~isempty(str_datenum)
      if (contains(Obs.time_units, 'day'))         % days since
        time = (S.reference_time + S.time) - str_datenum;
      else                                         % seconds since
        time = (S.reference_time + S.time/86400) - str_datenum;
      end
      time = time .* 24;                           % hours since
      S.hours = time;
    end
  end
  if isfield(Obs, 'lon')
    S.lon = Obs.lon(vindex);
  end
  if isfield(Obs, 'lat')
    S.lat = Obs.lat(vindex);
  end
  if isfield(Obs, 'depth')
    S.depth = Obs.depth(vindex);
  end
  if isfield(Obs, 'Xgrid')
    S.Xgrid = Obs.Xgrid(vindex);
  end
  if isfield(Obs, 'Ygrid')
    S.Ygrid = Obs.Ygrid(vindex);
  end
  if isfield(Obs, 'Zgrid')
    S.Zgrid = Obs.Zgrid(vindex);
  end
  if isfield(Obs, 'error')
    S.error = Obs.error(vindex);
  end
  if isfield(Obs, 'value')
    S.value = Obs.value(vindex);
    S.Nobs = length(S.value);
  end
  if isfield(Obs, 'hofx_initial')
    S.hofx_initial = Obs.hofx_initial(vindex);
  end
  if isfield(Obs, 'hofx_final')
    S.hofx_final = Obs.hofx_final(vindex);
  end
  if isfield(Obs, 'hofx')
    S.hofx = Obs.hofx(vindex);
  end
end

return
