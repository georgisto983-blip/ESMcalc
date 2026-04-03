#Talmi procedure calculations for transition probabilities

import argparse
import math
import json
import webbrowser
import os
from pathlib import Path


def load_json_file(path):
    with open(path, 'r') as f:
        return json.load(f)


def parse_input_data(data):
    # legacy input format: plain list or single nested list
    if isinstance(data, list):
        if len(data) == 1 and isinstance(data[0], list):
            return None, None, [{'method': 'Default', 'vector': data[0]}]
        return None, None, [{'method': 'Default', 'vector': data}]

    # modern format with nuclei info - single dataset (legacy):
    # {"source_nucleus": "104Cd", "target_nucleus": "103Ag", "vector": [25,11,8.9,0.53]}
    if isinstance(data, dict) and 'vector' in data:
        source = data.get('source_nucleus')
        target = data.get('target_nucleus')
        if 'vector' in data:
            vector = data['vector']
        elif 'input' in data:
            vector = data['input']
        else:
            raise ValueError('input_data object must contain key "vector" or "input"')
        return source, target, [{'method': 'Default', 'vector': vector}]

    # modern format with multiple datasets:
    # {"source_nucleus": "104Cd", "target_nucleus": "103Ag", "datasets": [...]}
    if isinstance(data, dict) and 'datasets' in data:
        source = data.get('source_nucleus')
        target = data.get('target_nucleus')
        datasets = data.get('datasets')
        if not isinstance(datasets, list) or len(datasets) == 0:
            raise ValueError('datasets must be a non-empty list')
        
        parsed_datasets = []
        for ds in datasets:
            if not isinstance(ds, dict):
                raise TypeError('Each dataset must be a dictionary')
            if 'vector' not in ds and 'input' not in ds:
                raise ValueError('Each dataset must contain "vector" or "input" key')
            
            vector = ds.get('vector') or ds.get('input')
            method = ds.get('method', 'Default')
            
            parsed_datasets.append({
                'source_nucleus': source,
                'method': method,
                'vector': vector
            })
        
        return source, target, parsed_datasets

    raise TypeError('Unsupported input_data format: expected list or dict')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Talmi B(E2) matrix-vector calculator')
    parser.add_argument('--input', type=str, default='input_data.json', help='path to input data JSON')
    parser.add_argument('--weights', type=str, default='weighting_factors.json', help='path to weighting factors JSON')
    args = parser.parse_args()

    input_data = load_json_file(args.input)
    weighting_factors = load_json_file(args.weights)

    source_nucleus, target_nucleus, input_vector = parse_input_data(input_data)


def evaluate_weighting_matrix(matrix):
    # convert numeric or string expressions to float values
    evaluated = []
    safe_globals = {'__builtins__': None, 'math': math}
    for row in matrix:
        eval_row = []
        for item in row:
            if isinstance(item, (int, float)):
                eval_row.append(float(item))
            elif isinstance(item, str):
                # some entries are expression strings; evaluate with math namespace
                val = eval(item, safe_globals, {})
                eval_row.append(float(val))
            else:
                raise ValueError(f'Unsupported coefficient type: {type(item)} in {item}')
        evaluated.append(eval_row)
    return evaluated


def multiply_matrix_vector(matrix, vector):
    m = evaluate_weighting_matrix(matrix)
    v = [float(x) for x in vector]
    n_rows = len(m)
    if n_rows == 0:
        return []
    n_cols = len(m[0])
    if n_cols != len(v):
        raise ValueError(f'Matrix column count {n_cols} does not match vector length {len(v)}')

    result = []
    for row in m:
        row_sum = 0.0
        for coeff, val in zip(row, v):
            row_sum += coeff * val
        result.append(row_sum)
    return result


def get_transition_labels():
    # Rows correspond to TABLE IV entries for j=9/2
    return [
        ('3/2', '5/2'),
        ('3/2', '7/2'),
        ('5/2', '7/2'),
        ('5/2', '9/2'),
        ('7/2', '9/2'),
        ('11/2', '7/2'),
        ('11/2', '9/2'),
        ('11/2', '13/2'),
        ('13/2', '9/2'),
        ('15/2', '11/2'),
        ('15/2', '13/2'),
        ('17/2', '13/2'),
        ('17/2', '15/2'),
        ('21/2', '17/2'),
    ]


def show_results_gui(title, labels, results_dict):
    """Generate and display results in an HTML table ready for PDF export.
    results_dict: {'method_name': list_of_values, ...}
    """
    
    # Generate HTML content
    html_content = f"""
    <!DOCTYPE html>
    <html lang="en">
    <head>
        <meta charset="UTF-8">
        <meta name="viewport" content="width=device-width, initial-scale=1.0">
        <title>B(E2) Results</title>
        <style>
            body {{
                font-family: Arial, sans-serif;
                margin: 20px;
                background-color: #f5f5f5;
            }}
            .container {{
                max-width: 1000px;
                margin: 0 auto;
                background-color: white;
                padding: 30px;
                border-radius: 8px;
                box-shadow: 0 2px 4px rgba(0,0,0,0.1);
            }}
            h1 {{
                text-align: center;
                color: #333;
                font-size: 18px;
                margin-bottom: 30px;
            }}
            table {{
                width: 100%;
                border-collapse: collapse;
                margin-top: 20px;
            }}
            th {{
                background-color: #4CAF50;
                color: white;
                padding: 12px;
                text-align: center;
                border: 1px solid #ddd;
            }}
            td {{
                padding: 10px;
                text-align: center;
                border: 1px solid #ddd;
            }}
            tr:nth-child(even) {{
                background-color: #f9f9f9;
            }}
            tr:hover {{
                background-color: #f0f0f0;
            }}
            .footer {{
                text-align: center;
                margin-top: 30px;
                font-size: 12px;
                color: #666;
            }}
            @media print {{
                body {{
                    margin: 0;
                    background-color: white;
                }}
                .container {{
                    box-shadow: none;
                    padding: 0;
                }}
            }}
        </style>
    </head>
    <body>
        <div class="container">
            <h1>{title}</h1>
            <table>
                <thead>
                    <tr>
                        <th>J<sub>i</sub></th>
                        <th>J<sub>f</sub></th>
"""
    
    # Add method headers
    for method in results_dict.keys():
        html_content += f"                        <th>B(E2) {method} [W.u.]</th>\n"
    
    html_content += """                    </tr>
                </thead>
                <tbody>
"""
    
    # Add table rows
    num_transitions = len(labels)
    for i, (ji, jf) in enumerate(labels):
        html_content += f"""                    <tr>
                        <td>{ji}</td>
                        <td>{jf}</td>
"""
        for method, values in results_dict.items():
            html_content += f"                        <td>{values[i]:.2f}</td>\n"
        html_content += "                    </tr>\n"
    
    html_content += """                </tbody>
            </table>
            <div class="footer">
                <p>Generated by Talmi Procedure Calculator</p>
            </div>
        </div>
    </body>
    </html>
    """
    
    # Save HTML file
    output_file = 'B_E2_results.html'
    with open(output_file, 'w') as f:
        f.write(html_content)
    
    print(f'\n>>> HTML file generated: {output_file}')
    
    # Try to open in default browser
    try:
        abs_path = os.path.abspath(output_file)
        webbrowser.open('file://' + abs_path)
        print('>>> Opening in default browser...')
    except Exception as e:
        print(f'>>> Could not auto-open browser: {e}')
        print(f'>>> Manually open: {os.path.abspath(output_file)}')


def main(input_file='input_data.json', weights_file='weighting_factors.json'):
    input_data = load_json_file(input_file)
    weighting_factors = load_json_file(weights_file)
    source_nucleus, target_nucleus, datasets = parse_input_data(input_data)

    numeric_matrix = evaluate_weighting_matrix(weighting_factors)
    labels = get_transition_labels()

    # Dictionary to store results for all methods
    all_results = {}
    
    # Process each dataset
    for dataset in datasets:
        input_vector = dataset['vector']
        method = dataset.get('method', 'Default')
        
        numeric_vector = [float(x) for x in input_vector]

        # use square root of vector values for B(E2) weighting
        sqrt_vector = [math.sqrt(x) if x >= 0 else float('nan') for x in numeric_vector]

        transition_probabilities = multiply_matrix_vector(numeric_matrix, sqrt_vector)

        # Square the final B(E2) values and round to 2 decimal places
        transition_probabilities = [round(val**2, 2) for val in transition_probabilities]
        
        all_results[method] = transition_probabilities

    # Create title
    if target_nucleus:
        title = f'Empirical Shell model calculations for {target_nucleus}'
    else:
        title = 'B(E2) Transition Probabilities'

    # Print console output for each method
    print(title)
    print()

    for method in all_results.keys():
        print(f'\nB(E2) transitions - {method}:')
        for (ji, jf), val in zip(labels, all_results[method]):
            print(f'  {ji} -> {jf}: {val:.2f} W.u.')

    # Show GUI/HTML with all results
    show_results_gui(title, labels, all_results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Talmi B(E2) matrix-vector calculator')
    parser.add_argument('--input', type=str, default='input_data.json', help='path to input data JSON')
    parser.add_argument('--weights', type=str, default='weighting_factors.json', help='path to weighting factors JSON')
    args = parser.parse_args()

    main(input_file=args.input, weights_file=args.weights)
