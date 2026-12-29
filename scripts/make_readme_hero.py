"""Generate theme-matched README hero artwork and its reduced-motion fallback."""

from __future__ import annotations

import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


OUT = Path(__file__).resolve().parents[1] / "docs" / "images"
WIDTH, HEIGHT, SCALE = 1200, 230, 2
FRAMES, FRAME_MS = 48, 100

THEMES = {
    "light": {
        "background": (243, 247, 252),
        "panel": (250, 252, 255),
        "border": (214, 225, 239),
        "title": (23, 43, 77),
        "body": (82, 100, 124),
        "muted": (113, 128, 150),
        "blue": (67, 131, 209),
        "teal": (24, 135, 127),
        "amber": (212, 128, 34),
        "track": (203, 216, 233),
        "spark": (120, 157, 199),
    },
    "dark": {
        "background": (17, 26, 39),
        "panel": (23, 35, 52),
        "border": (51, 71, 95),
        "title": (232, 238, 247),
        "body": (174, 187, 208),
        "muted": (145, 161, 183),
        "blue": (106, 168, 242),
        "teal": (71, 184, 171),
        "amber": (229, 166, 83),
        "track": (57, 76, 101),
        "spark": (95, 127, 163),
    },
}


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
    try:
        return ImageFont.truetype(name, size * SCALE)
    except OSError:
        return ImageFont.load_default(size=size * SCALE)


def render(theme: dict[str, tuple[int, ...]], frame: int) -> Image.Image:
    image = Image.new("RGB", (WIDTH * SCALE, HEIGHT * SCALE), theme["background"])
    draw = ImageDraw.Draw(image)

    def rounded(box, radius: int, fill, outline=None, width: int = 1) -> None:
        draw.rounded_rectangle(
            tuple(round(value * SCALE) for value in box),
            radius=radius * SCALE,
            fill=fill,
            outline=outline,
            width=width * SCALE,
        )

    def line(points, fill, width: int = 1) -> None:
        draw.line(
            [(round(x * SCALE), round(y * SCALE)) for x, y in points],
            fill=fill,
            width=width * SCALE,
            joint="curve",
        )

    def text(position, value: str, size: int, fill, bold: bool = False) -> None:
        draw.text(
            tuple(round(value * SCALE) for value in position),
            value,
            font=font(size, bold),
            fill=fill,
        )

    rounded((8, 8, 1192, 222), 22, theme["panel"], theme["border"], 1)

    # Quiet sequence texture keeps the banner decorative without suggesting data.
    for index, value in enumerate(("A", "C", "G", "T", "G", "A", "C", "T")):
        x = 68 + index * 29
        text((x, 38), value, 10, theme["spark"], True)
    text((68, 66), "H G T - S I T E    /    CANDIDATE SITE CALLING", 10, theme["teal"], True)
    text((66, 91), "Signal over chance", 40, theme["title"], True)
    text((68, 148), "Candidate junctions tested against the expected background", 14, theme["body"])
    text((68, 181), "READS   ·   EVIDENCE   ·   REVIEW", 10, theme["muted"], True)

    # A stylized sequence ribbon and candidate marker; this is not sample data.
    center_x, center_y = 952, 122
    strand_a, strand_b = [], []
    x_start, x_end = 720, 1152
    for index in range(181):
        x = x_start + (x_end - x_start) * index / 180
        phase = (x - x_start) / (x_end - x_start) * math.pi * 2.6
        wave = math.sin(phase)
        strand_a.append((x, 122 + 37 * wave))
        strand_b.append((x, 122 - 37 * wave))
    line(strand_a, theme["blue"], 3)
    line(strand_b, theme["teal"], 3)

    for index in range(7, 181, 12):
        x1, y1 = strand_a[index]
        x2, y2 = strand_b[index]
        line(((x1, y1), (x2, y2)), theme["track"], 2)

    marker_x = center_x
    marker_phase = (marker_x - x_start) / (x_end - x_start) * math.pi * 2.6
    marker_y_a = 122 + 37 * math.sin(marker_phase)
    marker_y_b = 122 - 37 * math.sin(marker_phase)
    draw.line(
        (round(marker_x * SCALE), round(65 * SCALE), round(marker_x * SCALE), round(181 * SCALE)),
        fill=theme["amber"],
        width=2 * SCALE,
    )

    pulse = (frame % FRAMES) / FRAMES
    pulse_radius = 9 + 2 * (0.5 + 0.5 * math.sin(2 * math.pi * pulse))
    outer_radius = 17 + 3 * (0.5 + 0.5 * math.sin(2 * math.pi * pulse))
    for x, y in ((marker_x, marker_y_a), (marker_x, marker_y_b)):
        draw.ellipse(
            (
                round((x - outer_radius) * SCALE),
                round((y - outer_radius) * SCALE),
                round((x + outer_radius) * SCALE),
                round((y + outer_radius) * SCALE),
            ),
            outline=theme["amber"],
            width=1 * SCALE,
        )
        draw.ellipse(
            (
                round((x - pulse_radius) * SCALE),
                round((y - pulse_radius) * SCALE),
                round((x + pulse_radius) * SCALE),
                round((y + pulse_radius) * SCALE),
            ),
            fill=theme["panel"],
            outline=theme["amber"],
            width=2 * SCALE,
        )
        draw.ellipse(
            (
                round((x - 3) * SCALE),
                round((y - 3) * SCALE),
                round((x + 3) * SCALE),
                round((y + 3) * SCALE),
            ),
            fill=theme["amber"],
        )

    # Low-contrast read fragments drift along the ribbon in a slow, seamless loop.
    travel = x_end - x_start
    for index, color in enumerate((theme["blue"], theme["teal"], theme["amber"])):
        x = x_start + ((frame * travel / FRAMES + index * travel / 3) % travel)
        phase = (x - x_start) / travel * math.pi * 2.6
        y = 122 + 37 * math.sin(phase)
        radius = 3.5
        draw.ellipse(
            (
                round((x - radius) * SCALE),
                round((y - radius) * SCALE),
                round((x + radius) * SCALE),
                round((y + radius) * SCALE),
            ),
            fill=color,
        )

    return image.resize((WIDTH, HEIGHT), Image.Resampling.LANCZOS)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for name, colors in THEMES.items():
        frames = [render(colors, frame) for frame in range(FRAMES)]
        frames[0].save(OUT / f"readme-hero-{name}.png", optimize=True)
        palette = frames[0].quantize(colors=96, method=Image.Quantize.MEDIANCUT)
        gif_frames = [frame.quantize(palette=palette, dither=Image.Dither.NONE) for frame in frames]
        gif_frames[0].save(
            OUT / f"readme-hero-motion-{name}.gif",
            save_all=True,
            append_images=gif_frames[1:],
            duration=FRAME_MS,
            loop=0,
            disposal=2,
            optimize=True,
        )


if __name__ == "__main__":
    main()
