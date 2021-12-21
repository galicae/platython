import datetime
import numpy as np


def timestamp(detail=2, text=""):
    """
    Prints a timestamp with optional text next to it.

    Parameters
    ----------
    detail : int (default: 2)
        The level of detail. 1 for date, 2 for date and time.
    text : str (default: "")
        Extra text to print on the right of the date.
    """
    now = datetime.datetime.now()
    if detail == 1:
        print("## %d-%02d-%02d %s" % (now.year, now.month, now.day, text))
    elif detail == 2:
        print(
            "## %d-%02d-%02d, %02d:%02d %s"
            % (now.year, now.month, now.day, now.hour, now.minute, text)
        )
    else:
        pass


def map_array_to_color(x, palette, xmax=None):
    if xmax is None:
        xmax = np.max(x)
    color = palette(x / xmax)
    return color