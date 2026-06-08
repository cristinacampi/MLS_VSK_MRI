function [f_orig, X_dsites, Y_dsites, Z_dsites ,dsites, X_epoints, ...
    Y_epoints, Z_epoints, epoints] = downsample3(orig, mesh_size)
    
    f_orig = orig(1:mesh_size:end,1:mesh_size:end,1:mesh_size:end);
    
    xMin = 1; xMax = size(f_orig,1);
    numPointsX = xMax; % Number of points in the x-dimension

    yMin = 1; yMax = size(f_orig,2);
    numPointsY = yMax; % Number of points in y-dimension

    zMin = 1; zMax = size(f_orig,3);
    numPointsZ = zMax; % Number of points in z-dimension

    % Current sites and evaluation points
    x = linspace(xMin, xMax, numPointsX);
    y = linspace(yMin, yMax, numPointsY);
    z = linspace(zMin, zMax, numPointsZ);
    [X_dsites,Y_dsites, Z_dsites] = meshgrid(x, y, z);

    % Meshgrid NOT in [0,1]^2
    dsites = [X_dsites(:), Y_dsites(:), Z_dsites(:)];  

    % data sites in [0,1]^2
    dsites = (dsites-min(dsites(:))) ./ (max(dsites(:))-min(dsites(:))); 

    %evaluation points
    xNew = linspace(xMin, xMax, size(orig,1));
    yNew = linspace(yMin, yMax, size(orig,2));
    zNew = linspace(zMin, zMax, size(orig,3));
    [X_epoints, Y_epoints, Z_epoints] = meshgrid(xNew, yNew, zNew);
    epoints =[X_epoints(:),Y_epoints(:), Z_epoints(:)]; 

    % evaluation points in [0,1]^2
    epoints = (epoints-min(epoints(:))) ./ (max(epoints(:))-min(epoints(:))); 

end