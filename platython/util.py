import datetime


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
