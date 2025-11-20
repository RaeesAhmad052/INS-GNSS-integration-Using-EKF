function [Pn, Pe, Pd, X, Y, Z] = LLLN2NED(Lat, Alt, dLat, dLong, dAlt, RN, RM)
% LLLN2NED  Convert small changes in geodetic coordinates to NED displacements
%
% Inputs:
%   Lat   - Current latitude (radians)
%   Alt   - Current altitude (meters)
%   dLat  - Change in latitude (radians)
%   dLong - Change in longitude (radians)
%   dAlt  - Change in altitude (meters)
%   RN    - Meridian radius of curvature (meters)
%   RM    - Transverse radius of curvature (meters)
%
% Outputs:
%   Pn - North displacement (meters)
%   Pe - East displacement  (meters)
%   Pd - Down displacement  (meters)
%   X  - Local X coordinate (East)  (meters)
%   Y  - Local Y coordinate (North) (meters)
%   Z  - Local Z coordinate (Altitude) (meters)

    % North displacement:
    % dLat [rad] * (Earth radius + altitude)
    Pn = dLat * (RM + Alt);

    % East displacement:
    % dLong [rad] * (Earth radius + altitude) * cos(latitude)
    Pe = dLong * (RN + Alt) * cos(Lat);

    % Down displacement:
    % Positive down = negative of altitude change
    Pd = -dAlt;

    % Local Cartesian coordinates:
    % By convention: X = East, Y = North, Z = Up (or altitude)
    X  = Pe;
    Y  = Pn;
    Z  = Alt;

end
