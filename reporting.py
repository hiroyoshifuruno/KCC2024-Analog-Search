import csv
from tqdm import tqdm


def progress(items, label, **options):
    return tqdm(items, desc=label, dynamic_ncols=True, mininterval=0.2, **options)


def save_table(handle, header):
    writer = csv.writer(handle)
    writer.writerow(header)
    return writer.writerow
