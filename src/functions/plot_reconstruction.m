
function plot_reconstruction(image, title_string, folder)

    figure;
    subplot(1,2,1)
    imagesc(image)
    title(title_string)
    colormap("gray")
    axis square
    subplot(1,2,2)
    histogram(image)
    axis square

    % save image
    fullFileName = fullfile(folder, [title_string '.png']);
    saveas(gcf, fullFileName);
    colorbar
end
            
       

     