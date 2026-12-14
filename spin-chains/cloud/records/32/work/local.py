"""Half-line entropy averages on specified closed subintervals, with the same error budget."""
from windows import F, OUT, run
import csv


if __name__ == '__main__':
    intervals = [('120', '125'), ('123', '125'), ('124', '249/2'),
                 ('130', '135'), ('131', '134'), ('132', '135')]
    with (OUT/'local26.csv').open('w') as stream:
        output = csv.writer(stream)
        output.writerow(['d','window','left','right','nodes','trapezoid_upper',
                         'curvature_padding','halfline_average_upper'])
        for left, right in intervals:
            row = run(26, 'local', 160, True, (F(left), F(right)))
            output.writerow(row)
            stream.flush()
            print(row, flush=True)
