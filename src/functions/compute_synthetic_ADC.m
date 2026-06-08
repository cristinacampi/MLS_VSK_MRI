% synthetic ADC (b0-b1000)

%le fette dalla 25 alla 37 (e oltre) non rappresentano un cervello intero, ma solo
%parti, come se mancassero dei pezzi

%abbiamo usato bert alla fine?

%per usare la DWI come funzione di scala bisogna costruirsela!!!
function [average_adc, average_adc_mu, average_adc_noise, average_adc_modified_snr] = compute_synthetic_ADC(path_freesurfer_segmentation, snr_coeff)
%brain_seg = niftiread('C:\Users\Utente\Desktop\dati_dal_170523\articoli problema free surfer\aseg.nii');
brain_seg = niftiread(path_freesurfer_segmentation);
brain_seg = double(brain_seg);
average_adc = brain_seg;
average_adc_mu = brain_seg;
average_adc_noise = brain_seg;
average_adc_modified_snr = brain_seg;

% Define the variable names and values
VariableNames = {
    'Frontal_Left_Gray_Matter', 'Left_Cerebral_Cortex', 3, [0.89,0.08]*10^-3;
    'Frontal_Right_Gray_Matter', 'Right_Cerebral_Cortex', 42, [0.91,0.08]*10^-3;
    'Occipital_Left_Gray_Matter', 'Left_Cerebral_Cortex', 3,[0.89,0.08]*10^-3;
    'Occipital_Right_Gray_Matter', 'Right_Cerebral_Cortex', 42, [0.91,0.08]*10^-3;
    'Parietal_Left_Gray_Matter', 'Left_Cerebral_Cortex', 3,[0.89,0.08]*10^-3;
    'Parietal_Right_Gray_Matter', 'Right_Cerebral_Cortex', 42,[0.91,0.08]*10^-3;
    'Cerebellum_Left_Gray_Matter', 'Left_Cerebellum_Cortex', 8, [0.84,0.12]*10^-3;
    'Cerebellum_Right_Gray_Matter', 'Right_Cerebellum_Cortex', 47, [0.80,0.14]*10^-3;
    'Frontal_Left_White_Matter', 'Left_Cerebral_White_Matter', 2, [0.70,0.07]*10^-3;
    'Frontal_Right_White_Matter', 'Right_Cerebral_White_Matter', 41, [0.71,0.07]*10^-3;
    'Occipital_Left_White_Matter', 'Left_Cerebral_White_Matter', 2, [0.70,0.07]*10^-3;
    'Occipital_Right_White_Matter', 'Right_Cerebral_White_Matter', 41, [0.71,0.07]*10^-3;
    'Parietal_Left_White_Matter', 'Left_Cerebral_White_Matter', 2, [0.70,0.07]*10^-3;
    'Parietal_Right_White_Matter', 'Right_Cerebral_White_Matter', 41, [0.71,0.07]*10^-3;
    'Cerebellum_Left_White_Matter', 'Left_Cerebellum_White_Matter', 7, [0.59,0.06]*10^-3;
    'Cerebellum_Right_White_Matter', 'Right_Cerebellum_White_Matter', 46, [0.59,0.07]*10^-3;
    'Deep_Gray_Matter_Left_Caudate_Nucleus', 'Left_Caudate', 11, [0.76,0.07]*10^-3;
    'Deep_Gray_Matter_Right_Caudate_Nucleus', 'Right_Caudate', 50, [0.76,0.07]*10^-3;
    'Deep_Gray_Matter_Left_Putamen', 'Left_Putamen', 12, [0.75,0.06]*10^-3;
    'Deep_Gray_Matter_Right_Putamen', 'Right_Putamen', 51, [0.74,0.06]*10^-3;
    'Deep_Gray_Matter_Left_Thalamus', 'Left_Thalamus_Proper', 10, [0.73,0.03]*10^-3;
    'Deep_Gray_Matter_Right_Thalamus', 'Right_Thalamus_Proper', 49, [0.73,0.03]*10^-3;
    'Left_Internal_Capsule', 'Left_IntCapsule_Ant', 155, [0.51,0.07]*10^-3;
    'Right_Internal_Capsule', 'Right_IntCapsule_Ant', 156, [0.52,0.07]*10^-3; %strano che FreeSurfer non prenda questi valori (155 e 156)! Zona grossa!
    'Left_Frontal_Horn_of_Ventricle', 'Left_Lateral_Ventricle', 4, [2.73,0.27]*10^-3;
    'Right_Frontal_Horn_of_Ventricle', 'Right_Lateral_Ventricle', 43, [2.74,0.27]*10^-3;
    'Left_Middle_Part_of_Ventricle', '3rd_Ventricle', 14, [3.02,0.16]*10^-3;
    'Right_Middle_Part_of_Ventricle', '3rd_Ventricle', 14, [3.02,0.16]*10^-3;
    'Left_Posterior_Horn_of_Ventricle', '4th_Ventricle', 15, [2.84,0.35]*10^-3;
    'Right_Posterior_Horn_of_Ventricle', '4th_Ventricle', 15, [2.84,0.35]*10^-3;
    'Brain_Stem','Brain_Stem', 16, [0.80,0.15]*10^-3;%preso valore simile al ponte (stessa zona)
    'Left_Inf_Lat_Vent', 'Left_Inf_Lat_Vent' , 5, [2.73,0.27]*10^-3;%presi valori di left lateral ventricle
    'Right_Inf_Lat_Vent', 'Right_Inf_Lat_Vent' , 44 ,[2.74,0.27]*10^-3;%presi valori di right lateral ventricle
    'Left_choroid_plexus','Left_choroid_plexus',31,[1.74,0.31]*10^-3;%preso valore medio per fascia età 41-60
    'Right_choroid_plexus','Right_choroid_plexus',63,[1.72,0.37]*10^-3%preso valore medio per fascia età 41-60
    'Left_Pallidum', 'Left_Pallidum', 13, [0.73, 0.03]*10^-3;
    'Right_Pallidum', 'Right_Pallidum', 52, [0.73, 0.03]*10^-3;
    'Left_Accumbens_area','Left_Accumbens_area', 26, [0.75, 0.1]*10^-3; % preso valore intermedio tra caudato e pallidum
    'Right_Accumbens_area','Right_Accumbens_area', 58, [0.75, 0.1]*10^-3; % preso valore intermedio tra caudato e pallidum
    'Optic_Chiasm', 'Optic_Chiasm', 85, [0.81,0.09]*10^-3;
    'CSF','CSF', 24 ,[3.42,0.1]*10^-3;
    'WM_hypointensities', 'WM_hypointensities',  77, [1.8,0.3]*10^-3; %%% valore messo a metà del valore dei ventricoli
    'CC_Posterior', 'CC_Posterior', 251, [0.75,0.15]*10^-3;
    'CC_Mid_Posterior','CC_Mid_Posterior', 252, [0.75,0.15]*10^-3;
    'CC_Central', 'CC_Central', 253, [0.75,0.15]*10^-3;
    'CC_Mid_Anterior', 'CC_Mid_Anterior', 254, [0.75,0.15]*10^-3;
    'CC_Anterior','CC_Anterior', 255, [0.75,0.15]*10^-3;
    
    'Right_Hippocampus', 'Right_Hippocampus', 53, [0.87,0.03]*10^-3;
    'Left_Hippocampus', 'Left_Hippocampus', 17, [0.88, 0.03]*10^-3;
    'Right_amygdala', 'Right_amygdala', 54, [0.77,0.02]*10^-3;
    'Left_amygdala', 'Left_amygdala', 18, [0.77,0.03]*10^-3;
    
    'Right_VentralDC', 'Right_VentralDC', 60, [0.73,0.03]*10^-3;
    'Left_VentralDC', 'Left_VentralDC', 28, [0.73,0.03]*10^-3;
    'Left_vessel','Left_vessel', 30, [0.32,0.01]; %valore preso da articolo principale Diffusion-Weighted MR Imaging in Normal Human Brains in Various Age Groups
    'Right_vessel', 'Right_vessel', 62,  [0.32,0.01]; %stessa cosa di left_vessel
};

% Create the MATLAB table
VariableTable = table(VariableNames(:, 1), VariableNames(:, 2), VariableNames(:, 3), VariableNames(:, 4), 'VariableNames', {'FreeSurfer', 'Normal ADC', 'FreeSurfer value', 'Normal ADC value'});

% Iterate over the rows of VariableTable
for i = 1:size(VariableTable, 1)
    region_name = VariableTable{i, 'FreeSurfer'};
    region_value = VariableTable{i, 'FreeSurfer value'};
    new_value = VariableTable{i, 'Normal ADC value'};
    
    % Define the mean (mu) and standard deviation (std) for the normal distribution
    new_value = new_value{1};
    mu = new_value(1);
    std = new_value(2);

    % Apply the mask to keep only the values within the region of interest
%     average_adc = random_values .* brain_seg;
    
    positions = find(brain_seg == region_value{1});
    
    % Generate random numbers from a normal distribution
    random_values = mu + std * randn(size(positions));
    
    % for computing signal to noise ratio
    noise_values = snr_coeff * std * randn(size(positions));
    signal_values = mu;

    % Replace image values where they match the region_value with the new_value
    average_adc(positions) = random_values;
    average_adc_mu(positions) = mu;
    average_adc_noise(positions) = noise_values;
    average_adc_modified_snr(positions) = mu + noise_values;
end

%calcolare SNR e aggiungo fattore alla parte di rumore
%diminuisco il rapporto segnale rumore (ho tanto segnale quanto rumore)
%se lo aumento ho piu segnale quanto rumore

% Assuming average_adc is a vector with values from 1 to 255
values_FS = 1:1:255;

% Set average_adc values to zero where values_FS is equal to 1:1:255 (se
% manca la definizione di qualche area del cervello)
average_adc(find(ismember(average_adc, values_FS))) = 0;
average_adc_mu(find(ismember(average_adc_mu, values_FS))) = 0;
average_adc_noise(find(ismember(average_adc_noise, values_FS))) = 0;


%%
% Unknown = 0;
% Left_Cerebral_Exterior = 1;
% Left_Cerebral_White_Matter = 2;
% Left_Cerebral_Cortex = 3;
% Left_Lateral_Ventricle = 4;
% Left_Inf_Lat_Vent = 5;
% Left_Cerebellum_Exterior = 6;
% Left_Cerebellum_White_Matter = 7;
% Left_Cerebellum_Cortex = 8;
% Left_Thalamus = 9;
% Left_Thalamus_Proper = 10;
% Left_Caudate = 11;
% Left_Putamen = 12;
% Left_Pallidum = 13;
% Ventricle_3rd = 14;
% Ventricle_4th = 15;
% Brain_Stem = 16;
% Left_Hippocampus = 17;
% Left_Amygdala = 18;
% Left_Insula = 19;
% Left_Operculum = 20;
% Line_1 = 21;
% Line_2 = 22;
% Line_3 = 23;
% CSF = 24;
% Left_Lesion = 25;
% Left_Accumbens_area = 26;
% Left_Substancia_Nigra = 27;
% Left_VentralDC = 28;
% Left_undetermined = 29;
% Left_vessel = 30;
% Left_choroid_plexus = 31;
% Left_F3orb = 32;
% Left_lOg = 33;
% Left_aOg = 34;
% Left_mOg = 35;
% Left_pOg = 36;
% Left_Stellate = 37;
% Left_Porg = 38;
% Left_Aorg = 39;
% Right_Cerebral_Exterior = 40;
% Right_Cerebral_White_Matter = 41;
% Right_Cerebral_Cortex = 42;
% Right_Lateral_Ventricle = 43;
% Right_Inf_Lat_Vent = 44;
% Right_Cerebellum_Exterior = 45;
% Right_Cerebellum_White_Matter = 46;
% Right_Cerebellum_Cortex = 47;
% Right_Thalamus = 48;
% Right_Thalamus_Proper = 49;
% Right_Caudate = 50;
% Right_Putamen = 51;
% Right_Pallidum = 52;
% Right_Hippocampus = 53;
% Right_Amygdala = 54;
% Right_Insula = 55;
% Right_Operculum = 56;
% Right_Lesion = 57;
% Right_Accumbens_area = 58;
% Right_Substancia_Nigra = 59;
% Right_VentralDC = 60;
% Right_undetermined = 61;
% Right_vessel = 62;
% Right_choroid_plexus = 63;
% Right_F3orb = 64;
% Right_lOg = 65;
% Right_aOg = 66;
% Right_mOg = 67;
% Right_pOg = 68;
% Right_Stellate = 69;
% Right_Porg = 70;
% Right_Aorg = 71;
% Ventricle_5th = 72;
% Left_Interior = 73;
% Right_Interior = 74;
% WM_hypointensities = 77;
% Left_WM_hypointensities = 78;
% Right_WM_hypointensities = 79;
% non_WM_hypointensities = 80;
% Left_non_WM_hypointensities = 81;
% Right_non_WM_hypointensities = 82;
% Left_F1 = 83;
% Right_F1 = 84;
% Optic_Chiasm = 85;
% Left_future_WMSA = 86;
% Right_future_WMSA = 87;
% future_WMSA = 88;
% Left_Amygdala_Anterior = 96;
% Right_Amygdala_Anterior = 97;
% Dura = 98;
% Left_wm_intensity_abnormality = 100;
% Left_caudate_intensity_abnormality = 101;
% Left_putamen_intensity_abnormality = 102;
% Left_accumbens_intensity_abnormality = 103;
% Left_pallidum_intensity_abnormality = 104;
% Left_amygdala_intensity_abnormality = 105;
% Left_hippocampus_intensity_abnormality = 106;
% Left_thalamus_intensity_abnormality = 107;
% Left_VDC_intensity_abnormality = 108;
% Right_wm_intensity_abnormality = 109;
% Right_caudate_intensity_abnormality = 110;
% Right_putamen_intensity_abnormality = 111;
% Right_accumbens_intensity_abnormality = 112;
% Right_pallidum_intensity_abnormality = 113;
% Right_amygdala_intensity_abnormality = 114;
% Right_hippocampus_intensity_abnormality = 115;
% Right_thalamus_intensity_abnormality = 116;
% Right_VDC_intensity_abnormality = 117;
% Epidermis = 118;
% Conn_Tissue = 119;
% SC_Fat_Muscle = 120;
% Cranium = 121;
% CSF_SA = 122;
% Muscle = 123;
% Ear = 124;
% Adipose = 125;
% Spinal_Cord = 126;
% Soft_Tissue = 127;
% Nerve = 128;
% Bone = 129;
% Air = 130;
% Orbital_Fat = 131;
% Tongue = 132;
% Nasal_Structures = 133;
% Globe = 134;
% Teeth = 135;
% Left_Caudate_Putamen = 136;
% Right_Caudate_Putamen = 137;
% Left_Claustrum = 138;
% Right_Claustrum = 139;
% Cornea = 140;
% Diploe = 142;
% Vitreous_Humor = 143;
% Lens = 144;
% Aqueous_Humor = 145;
% Outer_Table = 146;
% Inner_Table = 147;
% Periosteum = 148;
% Endosteum = 149;
% R_C_S = 150;
% Iris = 151;
% SC_Adipose_Muscle = 152;
% SC_Tissue = 153;
% Orbital_Adipose = 154;
% Left_IntCapsule_Ant = 155;
% Right_IntCapsule_Ant = 156;
% Left_IntCapsule_Pos = 157;
% Right_IntCapsule_Pos = 158;
% Left_Cerebral_WM_unmyelinated = 159;
% Right_Cerebral_WM_unmyelinated = 160;
% Left_Cerebral_WM_myelinated = 161;
% Right_Cerebral_WM_myelinated = 162;
% Left_Subcortical_Gray_Matter = 163;
% Right_Subcortical_Gray_Matter = 164;
% Skull = 165;
% Posterior_fossa = 166;
% Scalp = 167;
% Hematoma = 168;
% Left_Basal_Ganglia = 169;
% Right_Basal_Ganglia = 176;
% brainstem = 170;
% DCG = 171;
% Vermis = 172;
% Midbrain = 173;
% Pons = 174;
% Medulla = 175;
% Vermis_White_Matter = 177;
% SCP = 178;
% Floculus = 179;
% Left_Cortical_Dysplasia = 180;
% Right_Cortical_Dysplasia = 181;
% CblumNodulus = 182;
% Corpus_Callosum = 192;
% Left_hippocampal_fissure = 193;
% Left_CADG_head = 194;
% Left_subiculum = 195;
% Left_fimbria = 196;
% Right_hippocampal_fissure = 197;
% Right_CADG_head = 198;
% Right_subiculum = 199;
% Right_fimbria = 200;
% alveus = 201;
% perforant_pathway = 202;
% parasubiculum = 203;
% presubiculum = 204;
% subiculum = 205;
% CA1 = 206;
% CA2 = 207;
% CA3 = 208;
% CA4 = 209;
% GC_DG = 210;
% HATA = 211;
% fimbria = 212;
% lateral_ventricle = 213;
% molecular_layer_HP = 214;
% hippocampal_fissure = 215;
% entorhinal_cortex = 216;
% molecular_layer_subiculum = 217;
% Amygdala = 218;
% Cerebral_White_Matter = 219;
% Cerebral_Cortex = 220;
% Inf_Lat_Vent = 221;
% Perirhinal = 222;
% Cerebral_White_Matter_Edge = 223;
% Background = 224;
% Ectorhinal = 225;
% HP_tail = 226;
% Fornix = 250;
% CC_Posterior = 251;
% CC_Mid_Posterior = 252;
% CC_Central = 253;
% CC_Mid_Anterior = 254;
% CC_Anterior = 255;