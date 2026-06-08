function T = interpolation_procedure_new(adc, dwi, s, rbf_type, ep, vsk, ...
    method, th_canny, M, npu_fraction, images, th_metrics, tablename, CM)

% downsampling ADC
f = adc(1:s:end,1:s:end);
f_dwi = dwi(1:s:end,1:s:end);

%if images
%    plot_reconstruction(adc,'originale', folder_reconstruction)
%    plot_reconstruction(f,'downsampled ADC', folder_reconstruction)
%end

% Current sites and evaluation points
xMin = 1;
xMax = size(f,2);
numPointsX = xMax; % Number of points in the x-dimension
yMin = 1;
yMax = size(f,1);
numPointsY = yMax; % Number of points in each dimension for the regular meshgrid

x = linspace(xMin, xMax, numPointsX);
y = linspace(yMin, yMax, numPointsY);
[X_dsites,Y_dsites] = meshgrid(x, y);

% Meshgrid NOT in [0,1]^2
dsites_img =[X_dsites(:),Y_dsites(:)];  
dsites = dsites_img;

% Meshgrid in [0,1]^2
dsites = (dsites-min(dsites(:))) ./ (max(dsites(:))-min(dsites(:))); 

xNew = linspace(xMin, xMax, size(adc,2));
yNew = linspace(yMin, yMax, size(adc,1));
[X_epoints, Y_epoints] = meshgrid(xNew, yNew);

% Evaluation points, meshgrid NOT in [0,1]^2
epoints_img =[X_epoints(:),Y_epoints(:)];   
epoints = epoints_img;

% Meshgrid in [0,1]^2
epoints = (epoints-min(epoints(:))) ./ (max(epoints(:))-min(epoints(:)));  

%% Kernel choice

if strcmp(rbf_type,'matern')
    % Matern C0 RBF
    rbf = @(e,r) exp(-(e*r));
else
    % Gaussian RBF
    rbf = @(e,r) exp(-(e*r).^2); 
end

%% Scale functions

% Canny filter - edge detection

BW = edge(f,'canny',th_canny);
BW = double(BW);

% figure;
% imagesc(BW)
% title('canny filter on downsampled phantom adc')
% axis square

%% Partizione unità

N = size(f,1)^2;
npu = floor(((N)/(4))^(1/(M)));
npu = floor(npu/npu_fraction); % npu choice

%% Interpolation

% Reconstruction error table
columnNames = {'scaleFunction', 'interp2Method', 'maxError', 'RMSE', 'meanAbsDiff', 'meanFrob',...
    'meanRelDiff', 'ssimval', 'contrast', 'luminosity', 'structIndex', 'psnr'};
tableSize = [0, length(columnNames)];
variableTypes = [repmat({'double'}, 1, 2), repmat({'double'}, 1, length(columnNames)-2)];
T = table('Size', tableSize, 'VariableNames', columnNames, 'VariableTypes', variableTypes);
cellArrayTable = table2cell(T);

for i= 1:length(method)
    
    % Scale function: interpolated ADC (interp2)
    scale = interp2(X_dsites,Y_dsites,f,X_epoints,Y_epoints,method{i});
    scale_ds = interp2(X_dsites,Y_dsites,f,X_dsites,Y_dsites,method{i});
    
    % Scale function: canny filter (interp2)
    scale_canny = interp2(X_dsites, Y_dsites, BW, X_epoints, Y_epoints, method{i});
    scale_canny_ds = interp2(X_dsites, Y_dsites, BW, X_dsites, Y_dsites, method{i});

    % Scale function: dwi b0 (interp2)
    scale_dwi = interp2(X_dsites, Y_dsites, f_dwi, X_epoints, Y_epoints, method{i});
    scale_dwi_ds = interp2(X_dsites, Y_dsites, f_dwi, X_dsites, Y_dsites, method{i});
    
    % PU-VSDK interpolation
    % Scale: interpolated ADC (interp2)
    [fvsdk_adc_interp2] = vsdk_interp_PU(vsk,epoints,dsites,f,rbf,scale,scale_ds,M,npu,ep);
    
    % Scale: canny filter (interp2)
    [fvsdk_canny] = vsdk_interp_PU(vsk,epoints,dsites,f,rbf,scale_canny,scale_canny_ds,M,npu,ep);

    % Scale: dwi b0 (interp2)
    [fvsdk_dwi] = vsdk_interp_PU(vsk,epoints,dsites,f,rbf,scale_dwi,scale_dwi_ds,M,npu,ep);

    % Reconstruction of the interpolated image
    recontructed_adc_interp2 = reshape(fvsdk_adc_interp2,size(X_epoints,1),size(Y_epoints,2));
    recontructed_adc_canny = reshape(fvsdk_canny,size(X_epoints,1),size(Y_epoints,2));
    recontructed_adc_dwi = reshape(fvsdk_dwi,size(X_epoints,1),size(Y_epoints,2));

    % Values<0 are set to 0
    scale(scale<0)=0;
    recontructed_adc_interp2(recontructed_adc_interp2<0)=0;
    recontructed_adc_canny(recontructed_adc_canny<0)=0;
    recontructed_adc_dwi(recontructed_adc_dwi<0)=0;
    
    metrics = useful_metrics(adc,th_metrics,scale);
    newRow = [{'none', method{i}}, metrics];
    newRow = num2cell(newRow);
    cellArrayTable = [cellArrayTable; newRow];
   
    metrics = useful_metrics(adc,th_metrics,recontructed_adc_interp2);
    newRow = [{'adc', method{i}}, metrics];
    newRow = num2cell(newRow);
    cellArrayTable = [cellArrayTable; newRow];
    
    metrics = useful_metrics(adc,th_metrics,recontructed_adc_canny);
    newRow = [{'canny', method{i}}, metrics];
    newRow = num2cell(newRow);
    cellArrayTable = [cellArrayTable; newRow];

    metrics = useful_metrics(adc,th_metrics,recontructed_adc_dwi);
    newRow = [{'dwi b0', method{i}}, metrics];
    newRow = num2cell(newRow);
    cellArrayTable = [cellArrayTable; newRow];
    
    if images
        %plot ricostruzioni
        plot_MLS(f, recontructed_adc_interp2(:), recontructed_adc_canny(:), ...
            recontructed_adc_dwi(:), size(adc,1), size(adc,2), ...
            {['ADC rec: Meshsize:', num2str(s), ', scale: ', method{i}]} ...
            ,'Downsample', 'adc scale', 'the canny scale', 'dwi scale', CM)

        saveas(gcf, [method{i} '.png'])

        %plot_reconstruction(scale, ['interp2 ' method{i}], folder_reconstruction)
        %plot_reconstruction(recontructed_adc_interp2, ['VSK scale interpolated ADC interp2 ' method{i}], folder_reconstruction)
        %plot_reconstruction(recontructed_adc_canny, ['VSK scale interpolated canny interp2 ' method{i}], folder_reconstruction)
        %plot_reconstruction(recontructed_adc_dwi, ['VSK scale dwi b0 interp2 ' method{i}], folder_reconstruction)

        % plot errori
        %plot_error(adc, scale, ['diff orig e interp2 ' method{i}], 'diff relativa orig e interp2', folder_error)
        %plot_error(adc, recontructed_adc_interp2, ['diff orig e interp2 vsk ' method{i}], 'diff relativa orig e interp2 vsk', folder_error)
        %plot_error(adc, recontructed_adc_canny, ['diff orig e canny filter vsk ' method{i}], 'diff relativa orig e canny filter vsk', folder_error) 
        %plot_error(adc, recontructed_adc_dwi, ['diff orig e dwi b0 vsk ' method{i}], 'diff relativa orig e dwi b0 vsk', folder_error) 

    end   
end

%% classical RBF interpolation

% vsk = 0 - using classical RBF interp
%no_scale = interp2(X_dsites,Y_dsites,f,X_epoints,Y_epoints,'nearest'); %the 'nearest' parameter doesn't count, it is not used in this interpolation
%no_scale_ds = interp2(X_dsites,Y_dsites,f,X_dsites,Y_dsites,'nearest');
%[classical_RBF] = vsdk_interp_PU(0,epoints,dsites,f,rbf,no_scale,no_scale_ds,M,npu,ep);
%recontructed_adc_classical_RBF = reshape(classical_RBF,size(X_epoints,1),size(Y_epoints,2));

% Values<0 are set to 0
%recontructed_adc_classical_RBF(recontructed_adc_classical_RBF<0)=0;

%metrics = useful_metrics(adc,th_metrics,recontructed_adc_classical_RBF);
%newRow = [{'none', 'classical RBF'}, metrics];
%newRow = num2cell(newRow);
%cellArrayTable = [cellArrayTable; newRow];

% ENO INTERPOLATION
%metrics_ENO = ENO_interpolation(f, adc, th_metrics, images, folder_reconstruction, folder_error);
%newRow = [{'none', 'ENO'}, metrics_ENO];
%newRow = num2cell(newRow);
%cellArrayTable = [cellArrayTable; newRow];

% Table with interpolation results
T = cell2table(cellArrayTable, 'VariableNames', columnNames);
T = sortrows(T,"scaleFunction","descend");
writetable(T, tablename);

%if images
    %plot_reconstruction(recontructed_adc_classical_RBF, 'classical RBF',folder_reconstruction)
    %plot_error(adc, recontructed_adc_classical_RBF, 'diff orig e classical RBF', 'diff relativa orig e classical RBF',folder_error)
%end

%% Plot level sets of rbf and scale functions

% parametri plot curve livello scale function
%ep_plot = 0.01;
%levels = 3;
%center = 1500;

%if images
%    plot_level_sets_rbf(rbf, f, dsites, ep_plot, center, levels,'Matern C0 RBF');
%    plot_level_sets_scale_function(rbf, f, dsites, scale_ds, ep_plot, center, levels, 'Iterpolated ADC');
%    plot_level_sets_scale_function(rbf, f, dsites, scale_canny_ds, ep_plot, center, levels, 'Interpolated Canny');
%end
end
