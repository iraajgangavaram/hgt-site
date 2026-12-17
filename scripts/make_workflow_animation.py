"""Generate theme-aware workflow GIFs for the README.

Requires Pillow (`python -m pip install Pillow`). The static workflow SVGs remain
the fallback for readers who prefer reduced motion.
"""

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "images"
WIDTH, HEIGHT = 960, 190
SCALE = 2
FRAMES = 48
FRAME_MS = 75

THEMES = {
    "light": {
        "background": "#f5f8fc",
        "card": "#ffffff",
        "border": "#d5e0ed",
        "heading": "#172b4d",
        "body": "#52647c",
        "muted": "#718096",
        "blue": "#4383d1",
        "teal": "#18877f",
        "amber": "#d48022",
        "purple": "#7b61a8",
        "line": "#9aacc1",
        "track": "#dce5ef",
    },
    "dark": {
        "background": "#111a27",
        "card": "#172334",
        "border": "#33475f",
        "heading": "#e8eef7",
        "body": "#aebbd0",
        "muted": "#91a1b7",
        "blue": "#6aa8f2",
        "teal": "#47b8ab",
        "amber": "#e5a653",
        "purple": "#a98bdd",
        "line": "#7187a2",
        "track": "#2b3a4d",
    },
}


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
    try:
        return ImageFont.truetype(name, size * SCALE)
    except OSError:
        return ImageFont.load_default(size=size * SCALE)


def render(theme: dict[str, str], frame_number: int) -> Image.Image:
    image = Image.new("RGB", (WIDTH * SCALE, HEIGHT * SCALE), theme["background"])
    draw = ImageDraw.Draw(image)

    def rounded(box, radius, fill, outline=None, width=1):
        draw.rounded_rectangle(
            tuple(round(value * SCALE) for value in box),
            radius=radius * SCALE,
            fill=fill,
            outline=outline,
            width=width * SCALE,
        )

    def text(position, value, size, fill, bold=False):
        draw.text(
            tuple(round(value * SCALE) for value in position),
            value,
            font=font(size, bold),
            fill=fill,
        )

    rounded((16, 16, 944, 174), 18, theme["background"], theme["border"], 1)
    cards = [
        (32, 36, 216, 132, "01  INPUT", "FASTQ · BAM · donor", "choose the inputs you have", theme["blue"]),
        (264, 36, 216, 132, "02  PREPARE", "Prepare as needed", "mapping + taxon calls", theme["teal"]),
        (496, 36, 216, 132, "03  TEST", "Check each site", "observed support vs chance", theme["amber"]),
        (728, 36, 200, 132, "04  REVIEW", "Inspect results", "table · BED · VCF · HTML", theme["purple"]),
    ]

    for x, y, width, height, eyebrow, heading, detail, accent in cards:
        rounded((x, y, x + width, y + height), 12, theme["card"], theme["border"], 1)
        rounded((x, y, x + 5, y + height), 2, accent)
        text((x + 18, y + 17), eyebrow, 9, accent, True)
        text((x + 18, y + 39), heading, 14, theme["heading"], True)
        text((x + 18, y + 66), detail, 9, theme["body"])
        draw.ellipse(
            tuple(round(value * SCALE) for value in (x + 18, y + 91, x + 27, y + 100)),
            fill=accent,
        )
        draw.line(
            (round((x + 34) * SCALE), round((y + 95) * SCALE), round((x + width - 18) * SCALE), round((y + 95) * SCALE)),
            fill=theme["track"],
            width=2 * SCALE,
        )

    # Small moving read fragments travel along the four stage cards.
    track_start, track_end = 50, 906
    track_y = 152
    draw.line(
        (track_start * SCALE, track_y * SCALE, track_end * SCALE, track_y * SCALE),
        fill=theme["track"],
        width=2 * SCALE,
    )
    colors = [theme["blue"], theme["amber"], theme["teal"], theme["purple"]]
    travel = track_end - track_start
    for index, color in enumerate(colors):
        x = track_start + ((frame_number * 13 + index * 190) % travel)
        radius = 4
        draw.ellipse(
            tuple(round(value * SCALE) for value in (x - radius, track_y - radius, x + radius, track_y + radius)),
            fill=color,
        )

    return image.resize((WIDTH, HEIGHT), Image.Resampling.LANCZOS)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for name, colors in THEMES.items():
        frames = [render(colors, index) for index in range(FRAMES)]
        frames[0].save(
            OUT / f"workflow-motion-{name}.gif",
            save_all=True,
            append_images=frames[1:],
            duration=FRAME_MS,
            loop=0,
            optimize=True,
        )


if __name__ == "__main__":
    main()
