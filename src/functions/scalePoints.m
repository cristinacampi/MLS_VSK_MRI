% X_distes and Y_dsites must be n*n matrix that is the data sites in the
% grid form; 
% scale is the  vector containing the values that Interp2 interpolates; 
% X_epoints and Y_epoints must be m*m matrix that is the evaluation points in the
% grid form
% method is cell containing the methods that must be used for interpolation

function [scale_ds, ds_scaVal, scale_ep, ep_scaVal] = scalePoints(X_dsites, Y_dsites, scale, ...
    X_epoints, Y_epoints, method)

if ~iscell(method) 
    method = {method};
end

% scaled data sites
ds_scaVal = cellfun(@(c6) interp2(X_dsites,Y_dsites,scale, ...
    X_dsites,Y_dsites,c6), method, 'UniformOutput', 0);
ds_scaVal = cellfun(@(x) x(:), ds_scaVal, 'UniformOutput',0);
%ds_scaValStd = cellfun(@(x) (x - min(x))./(max(x) -  min(x)), ds_scaVal, 'UniformOutput',0);
scale_ds = cellfun(@(x) [X_dsites(:), Y_dsites(:), x], ds_scaVal, 'UniformOutput',0);

% scaled evaluation points
ep_scaVal = cellfun(@(c6) interp2(X_dsites,Y_dsites,scale, ...
    X_epoints,Y_epoints,c6), method, 'UniformOutput', 0);
ep_scaVal = cellfun(@(x) x(:), ep_scaVal, 'UniformOutput',0);
%ep_scaValStd = cellfun(@(x) (x - min(x))./(max(x) -  min(x)), ep_scaVal, 'UniformOutput',0);
scale_ep = cellfun(@(x) [X_epoints(:),Y_epoints(:), x], ep_scaVal, 'UniformOutput',0);

end