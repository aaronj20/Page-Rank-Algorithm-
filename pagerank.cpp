#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>

using namespace std;

//damping factor
const double DAMPING = 0.85;
//use for convergence check
const double EPSILON = 1e-6;
//max number of itterations
const int MAX_ITER = 100;

// Build list of incoming edges for each node in graph
vector<vector<int> > getIncomingLinks(const vector<vector<int> >& graph) {
    int n = graph.size();
    vector<vector<int>> incoming(n);
    for (int u = 0; u < n; ++u) {
        for (int v : graph[u]) {
            incoming[v].push_back(u);
        }
    }
    return incoming;
}

// create list of number of outgoing edges for each node
vector<int> getOutDegrees(const vector<vector<int> >& graph) {
    int n = graph.size();
    vector<int> out(n);
    for (int i = 0; i < n; ++i)
        out[i] = graph[i].size();
    return out;
}

//calculate page rank
vector<double> pageRank(const vector<vector<int> >& graph) {
    int n = graph.size();
    //initalize all to same rank
    vector<double> rank(n, 1.0 / n);
    vector<vector<int> > incoming = getIncomingLinks(graph);
    vector<int> outDegree = getOutDegrees(graph);

    for (int k = 0; k < MAX_ITER; ++k) {
        //fresh new rank
        vector<double> newRank(n, (1.0 - DAMPING) / n);
        for (int v = 0; v < n; ++v) {
            //for each node keep running sum of ranks
            double sum = 0.0;
            for (int u : incoming[v]) {
                if (outDegree[u] > 0)
                    sum += rank[u] / outDegree[u];
            }
            //apply damping factor
            newRank[v] += DAMPING * sum;
        }

        // Handle dangling nodes (those with no out-links)
        double danglingSum = 0.0;
        for (int u = 0; u < n; ++u) {
            if (outDegree[u] == 0)
                danglingSum += rank[u] / n;
        }
        for (int v = 0; v < n; ++v)
            newRank[v] += DAMPING * danglingSum;

        // Check convergence
        double diff = 0.0;
        for (int i = 0; i < n; ++i)
            //find absolute difference between new and old rank
            diff += fabs(newRank[i] - rank[i]);

        rank = newRank;
        //if the difference is small the pagerank has converged to a stable value
        if (diff < EPSILON)
            break;
    }

    return rank;
}

void printRank(const vector<double>& rank) {
    cout << fixed << setprecision(6); //limits decimal places
    for (int i = 0; i < rank.size(); ++i)
        cout << "Node " << i << ": " << rank[i] << endl;
}

int main() {
    vector<vector<int>> graph = {
        {1},    // 0 → 1
        {2},    // 1 → 2
        {}      // 2 → none
    };
    /*expected output
    one way chain, 0 gives all its rank and 2 takes all rank without giving 
    Node 0: 0.184417  
    Node 1: 0.341171  
    Node 2: 0.474413  
    */
    vector<vector<int>> graph2 = {
        {1},   //0 -> 1, 
        {0,2}, //1 -> 0, 1->2 
        {0}    //2 -> 0  
    };
   /* expected output
    3 node cycle, 0 has the highest because it has the most incomming edges
    1 has income from 0 which is most significant, 2 is lowest because it only receives income from 1 
    Node 0: 0.397400  
    Node 1: 0.387790  
    Node 2: 0.214811  
    */
    vector<vector<int>> graph3 = {
        {2}, //0 ->2
        {},  //1 -> none  
        {0}  //2 - > 0    
    };
    /*expected output
    1 is disjoint from the graph so it only is visited during random jump
    Node 0: 0.465116  
    Node 1: 0.069768  
    Node 2: 0.465116  
    */
    vector<vector<int>> graph4 = {
        {2,4,6},  //0 -> 2,4,6
        {3,5},    //1 -> 3,5
        {0,4},    //2 - >0,4
        {1,5},    //3 -> 1,5
        {2,6},    //4 ->2,6
        {3,1},    //5 -> 1,3
        {4,0}     //6-> 0,4
    };
    /*expected output
    //2 disjoint graps that are strongly connected
    odd nodes will have similar probability with each other
    even nodes will have similar probability with each other
    node 4 is the highest because it receives income from 0,2,6
    Node 0: 0.134127  
    Node 1: 0.142857  
    Node 2: 0.132586  
    Node 3: 0.142857  
    Node 4: 0.172129  
    Node 5: 0.142857  
    Node 6: 0.132586  
    */
    vector<vector<int>> graph5 = {
        {1,2,3}, //0-> 1,2,3
        {},      //1->none
        {},      //2->none
        {},    //3->none
        {5,6,7}, //4-> 5,6,7
        {},      //5->none
        {},     //6->none
        {}      //7->none
    };
    /*expected output
    2 disjoint stars
    0 and 4 give out but dont take anything so they're the lowest
    all dangling nodes receive equal rank due to redistribution
    Node 0: 0.103093  
    Node 1: 0.132302  
    Node 2: 0.132302  
    Node 3: 0.132302  
    Node 4: 0.103093  
    Node 5: 0.132302  
    Node 6: 0.132302  
    Node 7: 0.132302  
    */


    vector<double> result = pageRank(graph);
    cout << "PageRank results: 1 " << endl;
    printRank(result);
    vector<double> result2 = pageRank(graph2);
    cout << "PageRank results: 2" << endl;
    printRank(result2);
    vector<double> result3 = pageRank(graph3);
    cout << "PageRank results: 3" << endl;
    printRank(result3);
    vector<double> result4 = pageRank(graph4);
    cout << "PageRank results: 4" << endl;
    printRank(result4);
    vector<double> result5 = pageRank(graph5);
    cout << "PageRank results: 5" << endl;
    printRank(result5);
    return 0;
}
