function plot_MLS(image, vector1,vector2, vector3, m,n, ...
    plotTitle, subplot1title, subplot2title, subplot3title, subplot4title, CM)

    reconstructed_img = reshape(vector1,m,n);
    reconstructed_img2 = reshape(vector2,m,n);
    reconstructed_img3 = reshape(vector3,m,n);

    figure;
    sgtitle(plotTitle)

    subplot(2,2,1)
    imagesc(image)
    if CM == 1
        colormap("gray")
    end
    colorbar
    title(subplot1title)

    subplot(2,2,2)
    imagesc(reconstructed_img)
    if CM == 1
        colormap("gray")
    end
    colorbar
    title(subplot2title)

    subplot(2,2,3)
    imagesc(reconstructed_img2)
    if CM == 1
        colormap("gray")
    end
    colorbar
    title(subplot3title)

    subplot(2,2,4)
    imagesc(reconstructed_img3)
    if CM == 1
        colormap("gray")
    end
    colorbar
    title(subplot4title)

end