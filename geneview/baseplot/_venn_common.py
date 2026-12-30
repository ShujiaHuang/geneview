"""Drawing helpers shared by the schematic and proportional Venn backends."""
from matplotlib.colors import to_rgba


def less_transparent_color(color, alpha_factor=2):
    """Bump up color's alpha."""
    new_alpha = (1 + to_rgba(color)[3]) / alpha_factor
    return to_rgba(color, alpha=new_alpha)


def draw_text(ax, x, y, text, color="black", fontsize=14, ha="center", va="center"):
    """Wrapper for drawing text."""
    ax.text(
        x, y, text,
        fontsize=fontsize,
        color=color,
        horizontalalignment=ha,
        verticalalignment=va,
    )
