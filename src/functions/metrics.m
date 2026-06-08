% image must be give as a vector
function scores = metrics(orig, vectro)
    
    [m,n] = size(orig);
    mask = orig > 0;
    num_nz = sum(mask(:));

    rec_img = reshape(vectro,[m,n]);
    %img(img<0) = 0;

    diff = orig(mask) - rec_img(mask);

    maxerr = norm(rec_img(:) - orig(:),inf);
    rmse_err = sqrt(mean((rec_img(:) - orig(:)).^2));
    mean_abs_diff = sum(abs(diff))/num_nz;
    mean_frob = norm(diff,"fro");

    similarity_index = ssim(rec_img, orig);
    contrast_index = ssim(rec_img, orig,'Exponents',[0 1 0]);
    lum_index = ssim(rec_img,orig,'Exponents',[1 0 0]);
    struct_index = ssim(rec_img,orig,'Exponents',[0 0 1]);
    peaksnr = psnr(rec_img, orig);

   scores = [maxerr, rmse_err, mean_abs_diff, mean_frob, ...
       similarity_index, contrast_index, ...
       lum_index, struct_index, peaksnr];

end