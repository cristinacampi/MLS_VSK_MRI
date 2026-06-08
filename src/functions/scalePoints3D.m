% X_distes and Y_dsites must be n*n matrix that is the data sites in the
% grid form; 
% scale is the  vector containing the values that Interp2 interpolates; 
% X_epoints and Y_epoints must be m*m matrix that is the evaluation points in the
% grid form
% method is cell containing the methods that must be used for interpolation

% Output:
% ds_scaVal and ep_scaVal are the scale values, but they are not normalized
%into [0,1]^3.
% scale_ds and scale_ep are the augmented data and epoints with normalized
% sacled values

function [scale_ds, ds_scaVal, scale_ep, ep_scaVal] = scalePoints3D(X_dsites, Y_dsites, Z_dsites, ...
    funVal, X_epoints, Y_epoints, Z_epoints, method)

% scaled data sites
ds_scaVal = cellfun(@(c6) interp3(X_dsites,Y_dsites, Z_dsites, funVal, ...
    X_dsites, Y_dsites, Z_dsites, c6), method, 'UniformOutput', 0);
ds_scaVal_reshape = cellfun(@(x) x(:), ds_scaVal, 'UniformOutput',0);
ds_scaValStd = cellfun(@(x) (x - min(x))./(max(x) -  min(x)), ds_scaVal_reshape, 'UniformOutput',0);
scale_ds = cellfun(@(x) [X_dsites(:), Y_dsites(:), Z_dsites(:), x], ds_scaValStd, 'UniformOutput',0);

% scaled evaluation points
ep_scaVal = cellfun(@(c6) interp3(X_dsites, Y_dsites, Z_dsites, funVal, ...
    X_epoints, Y_epoints, Z_epoints, c6), method, 'UniformOutput', 0);
ep_scaVal_reshape = cellfun(@(x) x(:), ep_scaVal, 'UniformOutput',0);
ep_scaValStd = cellfun(@(x) (x - min(x))./(max(x) -  min(x)), ep_scaVal_reshape, 'UniformOutput',0);
scale_ep = cellfun(@(x) [X_epoints(:),Y_epoints(:), Z_epoints(:), x], ...
    ep_scaValStd, 'UniformOutput',0);

end