#include <iostream>
#include <vector>

using namespace std;

class Grid {
private:
    vector<vector<int>> grid;
    int rows, cols;

public:
    Grid(int r, int c) : rows(r), cols(c) {
        grid.resize(rows, vector<int>(cols, 0)); // Initialize with zeros
    }

    // Set a value at a specific position
    void setValue(int row, int col, int value) {
        if (row >= 0 && row < rows && col >= 0 && col < cols) {
            grid[row][col] = value;
        } else {
            cout << "Invalid position!" << endl;
        }
    }

    // Get a value from a specific position
    int getValue(int row, int col) {
        if (row >= 0 && row < rows && col >= 0 && col < cols) {
            return grid[row][col];
        } else {
            cout << "Invalid position!" << endl;
            return -1; // Return -1 for invalid access
        }
    }

    // Display the grid
    void display() {
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                cout << grid[i][j] << " ";
            }
            cout << endl;
        }
    }
};

int main() {
    Grid g(5, 5); // Create a 5x5 grid

    // Set some values
    g.setValue(2, 2, 10);
    g.setValue(0, 0, 5);
    g.setValue(4, 4, 3);

    // Display the grid
    g.display();

    return 0;
}
