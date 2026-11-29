using PrettyTables

"""
    table_format(; data_rows=:none, data_columns=:none, bottom=false)

Text table format with a horizontal line after the column labels,
horizontal lines after the `data_rows`, and vertical lines after the
`data_columns`, but no outer borders, except the bottom one if
`bottom`. This corresponds to the PrettyTables v2 options `hlines =
vcat(1, 1 .+ data_rows)` and `vlines = data_columns`.
"""
table_format(; data_rows=:none, data_columns=:none, bottom=false) =
    TextTableFormat(;
                    horizontal_line_at_beginning=false,
                    horizontal_line_after_column_labels=true,
                    horizontal_lines_at_data_rows=data_rows,
                    horizontal_line_after_data_rows=bottom,
                    vertical_line_at_beginning=false,
                    vertical_lines_at_data_columns=data_columns,
                    vertical_line_after_data_columns=false)

"""
    borderless_table_format

Text table format without any visible borders or lines; equivalent to
`tf_borderless` of PrettyTables v2. The vertical lines and the line
after the column labels are still present, but drawn using spaces.
"""
const borderless_table_format =
    TextTableFormat(;
                    borders=text_table_borders__borderless,
                    horizontal_line_at_beginning=false,
                    horizontal_line_after_data_rows=false)
