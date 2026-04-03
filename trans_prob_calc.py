#Talmi procedure calculations for transition probabilities

import argparse
import math
import json
import webbrowser
import os
from pathlib import Path
import tkinter as tk
from tkinter import ttk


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
    """Display results in a Tkinter GUI with toggle for experimental data only."""
    
    root = tk.Tk()
    root.title("B(E2) Results")
    root.geometry("1000x620")

    # Apply modern style
    style = ttk.Style(root)
    style.theme_use("clam")
    style.configure("Treeview",
                    font=("Consolas", 11),
                    rowheight=26,
                    fieldbackground="#f4f6f8",
                    background="#ffffff",
                    foreground="#333333")
    style.configure("Treeview.Heading",
                    font=("Helvetica", 12, "bold"),
                    foreground="#000000",
                    background="#d9e4f5")
    style.map("Treeview", background=[("selected", "#2a82d6")], foreground=[("selected", "#ffffff")])

    # Title label
    title_label = tk.Label(root, text=title, font=("Helvetica", 18, "bold"), bg="#e9eef5", fg="#1a1a1a")
    title_label.pack(fill=tk.X, pady=(0, 8), padx=10)
    
    # Frame for controls
    control_frame = tk.Frame(root)
    control_frame.pack(pady=5)
    
    # Toggle button
    toggle_var = tk.BooleanVar(value=False)  # False = show all, True = experimental only
    toggle_button = tk.Checkbutton(control_frame, text="Show Experimental Data Only", variable=toggle_var, command=lambda: update_table())
    toggle_button.pack()
    
    # Frame for table
    table_frame = tk.Frame(root)
    table_frame.pack(fill=tk.BOTH, expand=True, padx=10, pady=10)
    
    # Treeview for table
    columns = ["J_i", "J_f"] + list(results_dict.keys())
    tree = ttk.Treeview(table_frame, columns=columns, show="headings", height=16, selectmode='browse')

    # Alternating row colors
    tree.tag_configure('oddrow', background='#ffffff')
    tree.tag_configure('evenrow', background='#eef4fb')
    tree.tag_configure('nanrow', background='#fff2e5')
    
    # Define headings
    tree.heading("J_i", text="Jᵢ")
    tree.heading("J_f", text="Jᶠ")
    for method in results_dict.keys():
        tree.heading(method, text=f"B(E2) {method} [W.u.]")
    
    # Column widths and alignment
    tree.column("J_i", width=70, anchor="center")
    tree.column("J_f", width=70, anchor="center")
    for method in results_dict.keys():
        tree.column(method, width=140, anchor="center")
    
    # Scrollbars
    v_scrollbar = ttk.Scrollbar(table_frame, orient=tk.VERTICAL, command=tree.yview)
    h_scrollbar = ttk.Scrollbar(table_frame, orient=tk.HORIZONTAL, command=tree.xview)
    tree.configure(yscrollcommand=v_scrollbar.set, xscrollcommand=h_scrollbar.set)
    
    tree.grid(row=0, column=0, sticky="nsew")
    v_scrollbar.grid(row=0, column=1, sticky="ns")
    h_scrollbar.grid(row=1, column=0, sticky="ew")
    
    table_frame.grid_rowconfigure(0, weight=1)
    table_frame.grid_columnconfigure(0, weight=1)
    
    def update_table():
        # Clear existing items
        for item in tree.get_children():
            tree.delete(item)
        
        # Determine which methods to show
        if toggle_var.get():
            # Show only Experimental
            methods_to_show = ["Experimental"] if "Experimental" in results_dict else list(results_dict.keys())
        else:
            # Show all
            methods_to_show = list(results_dict.keys())
        
        # Update columns
        tree["columns"] = ["J_i", "J_f"] + methods_to_show
        tree["show"] = "headings"
        
        # Update headings
        tree.heading("J_i", text="Jᵢ")
        tree.heading("J_f", text="Jᶠ")
        tree.column("J_i", width=70, anchor="center")
        tree.column("J_f", width=70, anchor="center")
        for method in methods_to_show:
            tree.heading(method, text=f"B(E2) {method} [W.u.]")
            tree.column(method, width=140, anchor="center")
        
        # Insert data
        for i, (ji, jf) in enumerate(labels):
            values = [ji, jf]
            has_nan = False
            for method in methods_to_show:
                val = results_dict[method][i]
                if val is None or (isinstance(val, float) and math.isnan(val)):
                    values.append("n/a")
                    has_nan = True
                else:
                    values.append(f"{val:.2f}")

            row_tag = 'evenrow' if i % 2 == 0 else 'oddrow'
            if has_nan:
                row_tag = 'nanrow'

            tree.insert("", tk.END, values=values, tags=(row_tag,))
    
    # Initial table population
    update_table()
    
    root.mainloop()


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
