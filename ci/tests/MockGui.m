classdef MockGui < handle
    % Minimal stand-in for OspreyGUI (a handle class) for unit tests of
    % GUI helper functions. Not a test itself.
    properties
        controls = struct('act_x', 1, 'act_y', 1, 'act_z', 1);
        fit      = struct();
        load     = struct();
        process  = struct();
        layout   = struct();
    end
end
