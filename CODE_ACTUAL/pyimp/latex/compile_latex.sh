#!/usr/bin/bash
# Compile LaTeX figure with latexmk nonstopmode

cd "$(dirname "$0")"

echo "Generating connectivity files..."
python plotting/generate_latex_connectivity.py

cd latex

echo "Compiling TikZ/pgfplots figure..."
latexmk -pdf -f -interaction=nonstopmode truss_frame_figure.tex

# Copy to figures directory
if [ -f truss_frame_figure.pdf ]; then
    cp truss_frame_figure.pdf ../figures/
    echo "✓ PDF generated successfully: latex/truss_frame_figure.pdf"
    echo "✓ Copied to: figures/truss_frame_figure.pdf"
else
    echo "✗ Compilation failed. Check latex/truss_frame_figure.log for errors."
    exit 1
fi
