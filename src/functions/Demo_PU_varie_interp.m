%-------------------------------------------------------------------------%
%
% Usage:    run Demo.m
%           uncomment 'PLOT' section for images and singular values plot
%
% Goal:     script that gives an example for the computation of the 
%           VSDK interpolant
%
% Calls on: piecewise.m (function useful for piecewise definition of f
%           vsdk_interp.m (function which performs the VSDK interpolation
%
%-------------------------------------------------------------------------%

%clear all
%close all
clc
warning off
addpath('Functions') % Folder with needed functions

% load DWI
% dwi_b0_aux = dicomread('C:\Users\Utente\Desktop\lavoro\NEW_GUI_Meningioma\Data_auto\M001\DWI\DCM0001.dcm');
% dwi_b1000_aux = dicomread('C:\Users\Utente\Desktop\lavoro\NEW_GUI_Meningioma\Data_auto\M001\DWI\DCM0041.dcm');
dwi_b0_aux = dicomread('/Users/mac/Documents/phd/vsk/M001/DWI/DCM0001.dcm');
dwi_b1000_aux = dicomread('/Users/mac/Documents/phd/vsk/M001/DWI/DCM0041.dcm');

% load ADC
path_ADC = '/Users/mac/Documents/phd/vsk/M001/ADC/DCM0001.dcm';
f_aux = dicomread(path_ADC);
f_aux = double(f_aux);

% Step of the mesh
s1 = 2;
s2 = 1;

% downsample DWI
dwi_b0 = dwi_b0_aux(1:s1:end,1:s1:end);
dwi_b0 = double(dwi_b0);
dwi_b1000 = dwi_b1000_aux(1:s1:end,1:s1:end);
dwi_b1000 = double(dwi_b1000);

% downsample ADC
f = f_aux(1:s1:end,1:s1:end);

%% current sites and evaluation points
% Step of the mesh
s_mesh = 1;   
[X_dsites,Y_dsites] = meshgrid(1:s_mesh:size(f,2));  

% Meshgrid NOT in [0,1]^2
dsites_img =[X_dsites(:),Y_dsites(:)];  
dsites = dsites_img;

% Meshgrid in [0,1]^2
dsites = (dsites-min(dsites(:))) ./ (max(dsites(:))-min(dsites(:)));  

% Step of the mesh
s_mesh2 = 0.5;
[X_epoints,Y_epoints] = meshgrid(1:s_mesh2:size(f,2));  

% Evaluation points, meshgrid NOT in [0,1]^2
epoints_img =[X_epoints(:),Y_epoints(:)];   
epoints = epoints_img;

% Meshgrid in [0,1]^2
epoints = (epoints-min(epoints(:))) ./ (max(epoints(:))-min(epoints(:)));  

%% Kernel choice
% Gaussian RBF
%rbf = @(e,r) exp(-(e*r).^2); 

% Matern C0 RBF
rbf = @(e,r) exp(-(e*r));

%% Scale functions

% ADC signal intensity - relevant quantities
ratio = dwi_b0./dwi_b1000;
log_ratio = log(dwi_b0./dwi_b1000);
%set NaN values to 0
if numel(find(isnan(ratio)))~=0
    ratio(find(isnan(ratio)))=0;
end
if numel(find(isnan(log_ratio)))~=0
    log_ratio(find(isnan(log_ratio)))=0;
end

%% Partizione unità e scelta parametri
M = 2; % the space dimension
N = size(f,1)^2;
npu = floor(((N)/(4))^(1/(M)));

npu = npu/4; % npu choice
%ep = 1;
ep = 0.001; %ep between 0 and 1
vsk = 1; %vsk = 0 meaning we have classical RBF interpolation
images = 1; %images = 1 will plot all the reconstructions, histograms and recontruction errors
th = 1;
%%
% different methods for interp2
method = {'linear' 'nearest' 'cubic' 'makima' 'spline'};

f_orig = f_aux(1:end-1,1:end-1);
f_orig(f_orig==0)=1; % OCCHIO A QUESTO PER FARE IL CALCOLO DELL'ERRORE!!!!!
f_orig_vect = f_orig(:);

if images
    figure;
    subplot(1,2,1)
    imagesc(f_orig)
    title('originale')
    axis square
    subplot(1,2,2)
    histogram(f_orig)
    axis square
end

%reconstruction error table
%rows: scale function and interp2 method
%columns: mean norm2 error and structure similarity index
T = table();

for i= 1:length(method)
    
    % scale function: interpolated ADC (interp2)
    scale = interp2(X_dsites,Y_dsites,f,X_epoints,Y_epoints,method{i});
    scale_ds = interp2(X_dsites,Y_dsites,f,X_dsites,Y_dsites,method{i}); %?
    
    % scale function: interpolated ratio (interp2)
    scale_dwi = interp2(X_dsites, Y_dsites, ratio, X_epoints, Y_epoints, method{i});
    scale_dwi_ds = interp2(X_dsites, Y_dsites, ratio, X_dsites, Y_dsites, method{i});
    
    % scale function: log(interpolated ratio) (interp2)
    scale_log_dwi = interp2(X_dsites, Y_dsites, log_ratio, X_epoints, Y_epoints, method{i});
    scale_log_dwi_ds = interp2(X_dsites, Y_dsites, log_ratio, X_dsites, Y_dsites, method{i});
    
    
    % PU-VSDK interpolation
    % Scale: interpolated ADC (interp2)
    [fvsdk_adc_interp2] = vsdk_interp_PU(vsk,epoints,dsites,f,rbf,scale,scale_ds,M,npu,ep);
    
    % Scale: interpolated ratio (interp2)
    [fvsdk_dwi] = vsdk_interp_PU(vsk,epoints,dsites,f,rbf,scale_dwi,scale_dwi_ds,M,npu,ep);
    
    % Scale: log(interpolated ratio) (interp2)
    [fvsdk_log_dwi] = vsdk_interp_PU(vsk,epoints,dsites,f,rbf,scale_log_dwi,scale_log_dwi_ds,M,npu,ep);
        
    %reconstruction of the interpolated image
    recontructed_adc_interp2 = reshape(fvsdk_adc_interp2,sqrt(size(epoints,1)),sqrt(size(epoints,1)));
    recontructed_adc_dwi = reshape(fvsdk_dwi,sqrt(size(epoints,1)),sqrt(size(epoints,1)));
    recontructed_adc_log_dwi = reshape(fvsdk_log_dwi,sqrt(size(epoints,1)),sqrt(size(epoints,1)));

    %values<0 are set to 0
    scale(scale<0)=0;
    recontructed_adc_interp2(recontructed_adc_interp2<0)=0;
    recontructed_adc_dwi(recontructed_adc_dwi<0)=0;
    recontructed_adc_log_dwi(recontructed_adc_log_dwi<0)=0;
    
    %norm2 error scale
    aux = abs(f_orig-scale).^2;
    aux_vect=aux(:);
    diff_mean_norm2 = (sum(aux_vect)/sum(f_orig_vect))/(size(f_aux,2)-1)^2;

    [mean_abs_diff, mean_frob, mean_rel_diff, similarity_index, contrast_index, lum_index, struct_index] = useful_metrics(f_orig,th,scale);
    T.scaleFunction{i} = 'none';
    T.interp2Method{i} = method{i};
    T.meanAbsDiff{i} = mean_abs_diff;
    T.meanFrob{i} = mean_frob;
    T.meanRelDiff{i} = mean_rel_diff;
    T.ssimval{i} = similarity_index;
    T.contrast{i} = contrast_index;
    T.luminosity{i} = lum_index;
    T.structIndex{i} = struct_index;
    
    
    %norm2 error recontructed_adc_interp2
    aux = abs(f_orig-recontructed_adc_interp2).^2;
    aux_vect=aux(:);
    diff_mean_norm2 = (sum(aux_vect)/sum(f_orig_vect))/(size(f_aux,2)-1)^2;
    
    [mean_abs_diff, mean_frob, mean_rel_diff, similarity_index, contrast_index, lum_index, struct_index] = useful_metrics(f_orig,th,recontructed_adc_interp2);
    T.scaleFunction{i+length(method)} = 'interpolated adc';
    T.interp2Method{i+length(method)} = method{i};
    T.meanAbsDiff{i+length(method)} = mean_abs_diff;
    T.meanFrob{i+length(method)} = mean_frob;
    T.meanRelDiff{i+length(method)} = mean_rel_diff;
    T.ssimval{i+length(method)} = similarity_index;
    T.contrast{i+length(method)} = contrast_index;
    T.luminosity{i+length(method)} = lum_index;
    T.structIndex{i+length(method)} = struct_index;
    
    %norm2 error recontructed_adc_dwi
    aux = abs(f_orig-recontructed_adc_dwi).^2;
    aux_vect=aux(:);
    diff_mean_norm2 = (sum(aux_vect)/sum(f_orig_vect))/(size(f_aux,2)-1)^2;
    
    [mean_abs_diff, mean_frob, mean_rel_diff, similarity_index, contrast_index, lum_index, struct_index] = useful_metrics(f_orig,th,recontructed_adc_dwi);
    T.scaleFunction{i+2*length(method)} = 'ratio';
    T.interp2Method{i+2*length(method)} = method{i};
    T.meanAbsDiff{i+2*length(method)} = mean_abs_diff;
    T.meanFrob{i+2*length(method)} = mean_frob;
    T.meanRelDiff{i+2*length(method)} = mean_rel_diff;
    T.ssimval{i+2*length(method)} = similarity_index;
    T.contrast{i+2*length(method)} = contrast_index;
    T.luminosity{i+2*length(method)} = lum_index;
    T.structIndex{i+2*length(method)} = struct_index;
    
    
    %norm2 error recontructed_adc_log_dwi
    aux = abs(f_orig-recontructed_adc_log_dwi).^2;
    aux_vect=aux(:);
    diff_mean_norm2 = (sum(aux_vect)/sum(f_orig_vect))/(size(f_aux,2)-1)^2;
    
        
    [mean_abs_diff, mean_frob, mean_rel_diff, similarity_index, contrast_index, lum_index, struct_index] = useful_metrics(f_orig,th,recontructed_adc_log_dwi);
    T.scaleFunction{i+3*length(method)} = 'log(ratio)';
    T.interp2Method{i+3*length(method)} = method{i};
    T.meanAbsDiff{i+3*length(method)} = mean_abs_diff;
    T.meanFrob{i+3*length(method)} = mean_frob;
    T.meanRelDiff{i+3*length(method)} = mean_rel_diff;
    T.ssimval{i+3*length(method)} = similarity_index;
    T.contrast{i+3*length(method)} = contrast_index;
    T.luminosity{i+3*length(method)} = lum_index;
    T.structIndex{i+3*length(method)} = struct_index;
    

    % PLOT RECONSTRUCTIONS
    if images
        figure;
        subplot(1,2,1)
        imagesc(scale)
        title(['interp2 ' method{i}])
        axis square
        subplot(1,2,2)
        histogram(scale)
        axis square
        
        figure;
        subplot(1,2,1)
        imagesc(recontructed_adc_interp2);
        title(['VSK scale interpolated ADC interp2 ' method{i}])
        axis square
        subplot(1,2,2)
        histogram(recontructed_adc_interp2)
        axis square
        
        figure;
        subplot(1,2,1)
        imagesc(recontructed_adc_dwi);
        title(['VSK scale interpolated ratio interp2 '  method{i}])
        axis square
        subplot(1,2,2)
        histogram(recontructed_adc_dwi)
        axis square
        
        figure;
        subplot(1,2,1)
        imagesc(recontructed_adc_log_dwi);
        title(['VSK scale log(interpolated ratio) interp2 ' method{i}])
        axis square
        subplot(1,2,2)
        histogram(recontructed_adc_log_dwi)
        axis square
    
        %PLOT ERRORS
        figure;
        subplot(1,2,1)
        imagesc(abs(f_orig-scale))
        title(['diff orig e interp2 ' method{i}])
        axis square
        subplot(1,2,2)
        imagesc(abs(f_orig-scale)./abs(f_orig))
        title('diff relativa orig e interp2')
        axis square

        figure;
        subplot(1,2,1)
        imagesc(abs(f_orig-recontructed_adc_interp2))
        title(['diff orig e interp2 vsk ' method{i}])
        axis square
        subplot(1,2,2)
        imagesc(abs(f_orig-recontructed_adc_interp2)./abs(f_orig))
        title('diff relativa orig e interp2 vsk')
        axis square

        figure;
        subplot(1,2,1)
        imagesc(abs(recontructed_adc_dwi-f_orig))
        title(['diff orig e ratio vsk ' method{i}])
        axis square
        subplot(1,2,2)
        imagesc(abs(recontructed_adc_dwi-f_orig)./abs(f_orig))
        title('diff relativa orig e ratio vsk')
        axis square
 
        figure;
        subplot(1,2,1)
        imagesc(abs(recontructed_adc_log_dwi-f_orig))
        title(['diff orig e log(ratio) vsk ' method{i}])
        axis square
        subplot(1,2,2)
        imagesc(abs(recontructed_adc_log_dwi-f_orig)./abs(f_orig))
        title('diff relativa orig e log(ratio) vsk')
        axis square
    end

    
end

%% classical RBF interpolation

% NON STO USANDO DAVVERO LE FUNZIONI DI SCALA (vsk = 0, primo parametro di vdsk_interp_PU)
no_scale = interp2(X_dsites,Y_dsites,f,X_epoints,Y_epoints,'nearest'); %the method doesn't count, it is not used in this interpolation
no_scale_ds = interp2(X_dsites,Y_dsites,f,X_dsites,Y_dsites,'nearest');
[classical_RBF] = vsdk_interp_PU(0,epoints,dsites,f,rbf,no_scale,no_scale_ds,M,npu,ep);
recontructed_adc_classical_RBF = reshape(classical_RBF,size(X_epoints,1),size(Y_epoints,2));

%values<0 are set to 0
no_scale(no_scale<0)=0;
recontructed_adc_classical_RBF(recontructed_adc_classical_RBF<0)=0;

[mean_abs_diff, mean_frob, mean_rel_diff, similarity_index, contrast_index, lum_index, struct_index] = useful_metrics(f_orig,th,recontructed_adc_classical_RBF);
table_height_now = height(T)+1;
T.scaleFunction{table_height_now} = 'none';
T.interp2Method{table_height_now} = 'classical RBF';
T.meanAbsDiff{table_height_now} = mean_abs_diff;
T.meanFrob{table_height_now} = mean_frob;
T.meanRelDiff{table_height_now} = mean_rel_diff;
T.ssimval{table_height_now} = similarity_index;
T.contrast{table_height_now} = contrast_index;
T.luminosity{table_height_now} = lum_index;
T.structIndex{table_height_now} = struct_index;

% %% prova con interpolazione nel K space
% dicomInfo = dicominfo(path_ADC);
% complexImage = f .* exp(1i * 0); 
% %realImage = squeeze(f(:, :, 1, 1));  % Assuming single-channel image
% kSpaceData = fftshift(fft2(complexImage));
% 
% %change metadata since the original image is undersampled --> non uso
% %queste info!
% size_f = size(complexImage);
% dicomInfo.Width = size_f(2);
% dicomInfo.Height = size_f(1);
% 
% % Extract relevant information from DICOM metadata
% fovX = dicomInfo.PixelSpacing(1) * dicomInfo.Width;   % Field of view in X direction %NON SERVE
% fovY = dicomInfo.PixelSpacing(2) * dicomInfo.Height;  % Field of view in Y direction %NON SERVE
% kSpaceSizeX = size(kSpaceData, 2);  % Number of samples in X direction
% kSpaceSizeY = size(kSpaceData, 1);  % Number of samples in Y direction
% 
% % Define frequency axes
% kX = linspace(-1/(2*dicomInfo.PixelSpacing(1)), 1/(2*dicomInfo.PixelSpacing(1)), kSpaceSizeX);
% kY = linspace(-1/(2*dicomInfo.PixelSpacing(2)), 1/(2*dicomInfo.PixelSpacing(2)), kSpaceSizeY);
% 
% [kXGrid, kYGrid] = meshgrid(kX, kY);
% % Plot magnitude
% figure;
% surf(kXGrid, kYGrid, abs(kSpaceData));
% title('Magnitude of k-Space Data');
% xlabel('kX');
% ylabel('kY');
% zlabel('Magnitude');
% 
% % % Plot phase
% % figure;
% % surf(kXGrid, kYGrid, angle(kSpaceData));
% % title('Phase of k-Space Data');
% % xlabel('kX');
% % ylabel('kY');
% % zlabel('Phase');
% 
% originalSize = size(kSpaceData);  % Size of the original k-space data
% desiredSize = 2*originalSize;
% paddingSize = [desiredSize(1)-originalSize(1), desiredSize(2)-originalSize(2)];
% 
% paddedKSpaceData = padarray(kSpaceData, paddingSize, 0, 'post');
% 
% reconstructedImage = ifft2(ifftshift(paddedKSpaceData));
% 
% finalImage = abs(reconstructedImage);  % Magnitude of the reconstructed image
% 
% figure;imagesc(finalImage);
% 
% %norm2 error 0 padding k space
% finalImage = finalImage(1:end-1,1:end-1);
% aux = abs(f_orig-finalImage).^2;
% aux_vect=aux(:);
% diff_mean_norm2 = (sum(aux_vect)/sum(f_orig_vect))/(size(f_aux,2)-1)^2;
% 
% table_height_now = height(T)+1;
% T.scale_function{table_height_now} = 'none';
% T.interp2_method{table_height_now} = 'zero padding kspace';
% T.relative_err{table_height_now} = diff_mean_norm2;
% T.ssimval{table_height_now} = ssim(finalImage,f_orig);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%


% %% fare un for come per interp2 ma con imresize!!!
% %sinc interpolation done by matlab
% % Define the desired output size
% outputSize = desiredSize;  % New image size
% 
% % Perform sinc interpolation
% resizedImage_sinc = imresize(f_aux, outputSize, 'Method', 'sinc');
% 
% % Display the original and resized images
% figure;
% subplot(1, 2, 1);
% imshow(f_aux);
% title('Original Image');
% subplot(1, 2, 2);
% imshow(resizedImage_sinc);
% title('Sinc Interpolated Image');
% 
% %norm2 error sinc matlab
% resizedImage_sinc = resizedImage_sinc(1:end-1,1:end-1);
% aux = abs(f_orig-resizedImage_sinc).^2;
% aux_vect=aux(:);
% diff_mean_norm2 = (sum(aux_vect)/sum(f_orig_vect))/(size(f_aux,2)-1)^2;
% 
% table_height_now = height(T)+1;
% T.scale_function{table_height_now} = 'none';
% T.interp2_method{table_height_now} = 'sinc matlab';
% T.relative_err{table_height_now} = diff_mean_norm2;
% T.ssimval{table_height_now} = ssim(resizedImage_sinc,f_orig);


%% 
% OutputPath = 'C:\Users\Utente\Desktop\dati_dal_170523\codici vsk\vsk_medical_2d_PU';
% 
% %save interpolation in dicom format
% INFO_MR = dicominfo(path_ADC); %ATTENZIONE A CAMBIARE I METADATI, ORA HO INTERPOLATO!
% I_MR = recontructed_adc_dwi;
% INFO_MR.Rows = size(recontructed_adc_dwi,1);
% INFO_MR.Columns = size(recontructed_adc_dwi,2);
% INFO_MR.Width = size(recontructed_adc_dwi,1);
% INFO_MR.Height = size(recontructed_adc_dwi,2);
% 
% prova = dicomwrite(I_MR,OutputPath,INFO_MR,'CreateMode','copy');
% 
% % slices from dicom to nifti
% path_t1 = 'C:\Users\Utente\Desktop\lavoro\NEW_GUI_Meningioma\Data_auto\M001\T1\DCM0011.dcm';
% 
% dicm2nii(path_ADC,OutputPath,'.nii.gz' ,'ADC');
% dicm2nii(path_t1,OutputPath,'.nii.gz' ,'T1');
% 
