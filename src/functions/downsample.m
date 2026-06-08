function [f_adc, X_dsites, Y_dsites ,dsites, X_epoints, ...
    Y_epoints, epoints] = downsample(adc, mesh_size)
    
    f_adc = adc(1:mesh_size:end,1:mesh_size:end);
    
    xMin = 1; xMax = size(f_adc,2);
    numPointsX = xMax; % Number of points in the x-dimension

    yMin = 1; yMax = size(f_adc,1);
    numPointsY = yMax; % Number of points in y-dimension
    
    % Current sites and evaluation points
    x = linspace(xMin, xMax, numPointsX);
    y = linspace(yMin, yMax, numPointsY);
    [X_dsites,Y_dsites] = meshgrid(x, y);

    % Meshgrid NOT in [0,1]^2
    dsites_img = [X_dsites(:),Y_dsites(:)];  
    dsites = dsites_img;

    % data sites in [0,1]^2
    dsites = (dsites-min(dsites(:))) ./ (max(dsites(:))-min(dsites(:))); 

    %evaluation points
    xNew = linspace(xMin, xMax, size(adc,2));
    yNew = linspace(yMin, yMax, size(adc,1));
    [X_epoints, Y_epoints] = meshgrid(xNew, yNew);
    epoints_img =[X_epoints(:),Y_epoints(:)];   
    epoints = epoints_img;

    % evaluation points in [0,1]^2
    epoints = (epoints-min(epoints(:))) ./ (max(epoints(:))-min(epoints(:))); 

end