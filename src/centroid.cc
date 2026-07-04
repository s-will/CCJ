#include "base_types.hh"
#include "part_func.hh"
#include "h_struct.hh"

#include <string>
#include <iostream>
#include <vector>


/* compute the centroid structure of the ensemble, i.e. the strutcure
 * with the minimal average distance to all other structures
 * <d(S)> = \sum_{(i,j) \in S} (1-p_{ij}) + \sum_{(i,j) \notin S} p_{ij}
 * Thus, the centroid is simply the structure containing all pairs with
 * p_ij>0.5
 */
std::string W_final_pf::compute_centroid(pf_t &dist, pf_t &diversity){
    dist = 0;
    diversity = 0;
    pf_t p = 0;
    std::string centroid = std::string(n, '.');
    std::vector<int> fres(n,-2);

    for (cand_pos_t i = 1; i <= n; i++){
        for (cand_pos_t j = i + 1; j <= n; j++) {
            std::pair<cand_pos_tu, cand_pos_tu> base_pair(i, j);
            p = (pf_t)samples[base_pair] / num_samples;
            diversity += p*(1.0-p);
            if (p > 0.5) {
                /* regular base pair */
                fres[i-1] = j-1;
                fres[j-1] = i-1;
                dist += (1 - p);
            } else {
                dist += p;
            }
        }
    }
    diversity*=2; // As there are two sides of a base pair
    fill_structure(fres,centroid);
    return centroid;
}


/**
 * If I have an unpaired matrix, I can try to walk through one and get all pairings.
 * The second pass, I will do the same stack for pushing, but I will also have another for the fatgraph
 * If either stack is empty and you get to and opening base (op), you push it into the string. If the distance between the two bases of the same
 * type is filled with only unpaired relative to its parent, you skip adding it to the fatgraph. Popping from the stack does not affect this calculation
 * because as long as the stack has something inside that an internal could form from, popping won't affect it.
 * So when adding another op to the stack when the stack is not empty. I get the cp from the ptable and look at whether there is anything between i and ip and jp and j
 * This should ensure that I am always
*/
void generate_pt(std::string &structure, std::vector<int> &fres, std::vector<int> &up, int n){
    std::vector<int> paren,square,curly,angled;
    int count = 0;

    for(int j = 0;j<n;++j){
        switch(structure[j]){
            case '(': paren.push_back(j); count = 0; break;
            case '[': square.push_back(j); count = 0; break;
            case '{': curly.push_back(j); count = 0; break;
            case '<': angled.push_back(j); count = 0; break;
            case ')': { int i = paren.back();  paren.pop_back();  fres[i] = j; fres[j] = i; count = 0; break; }
            case ']': { int i = square.back(); square.pop_back(); fres[i] = j; fres[j] = i; count = 0; break; }
            case '}': { int i = curly.back();  curly.pop_back();  fres[i] = j; fres[j] = i; count = 0; break; }
            case '>': { int i = angled.back(); angled.pop_back(); fres[i] = j; fres[j] = i; count = 0; break; }
            default:  up[j] = ++count; break;
        }
    }
    for(auto *stack : {&paren, &square, &curly, &angled}){
        if(!stack->empty()){
            std::cerr << "Error: unmatched brackets in: " << structure << std::endl;
            exit(1);
        }
    }
}
// i and j are the structured part
static inline bool empty_region(const std::vector<int> &up, int i, int j){
    return up[j-1] >= j-i-1;
}
// By having a function that deals with the fatgraph index on a per bracket type basis, it will be easier to expand this later if needed
static inline void process_bracket(std::string &structure, std::string &fatgraph, std::string &fatgraph_full, cand_pos_t j,const std::vector<int> &fres,const  std::vector<int> &up,std::vector<int> &stack, char open, char close){
    if(structure[j] == open){
          if(stack.empty()){
            stack.push_back(j);
            fatgraph_full[j] = open;
            fatgraph+=open;
          } else {
              cand_pos_t pparent = stack.back();
              if (!empty_region(up,pparent,j) || !empty_region(up,fres[j],fres[pparent])){
                stack.push_back(j);
                fatgraph_full[j] = open;
                fatgraph+=open;
              }else{
                stack.push_back(j);
              }
          }
      }
      if(structure[j] == close){
          cand_pos_t i = stack.back();
          stack.pop_back();
          if(fatgraph_full[i] == open){
              fatgraph_full[j] = close;
              fatgraph+=close;
          }
      }
}

std::string generate_fatgraph(std::string &structure,const std::vector<int> &fres,const  std::vector<int> &up, const cand_pos_t n){
    std::vector<int> paren;
    std::vector<int> sb;
    paren.reserve(n/2);
    std::string fatgraph_full = std::string(n,'.');
    std::string fatgraph = "";
   for(cand_pos_t j = 0;j<n;++j){
    process_bracket(structure,fatgraph,fatgraph_full,j,fres,up,paren,'(',')');
    process_bracket(structure,fatgraph,fatgraph_full,j,fres,up,sb,'[',']');
    process_bracket(structure,fatgraph,fatgraph_full,j,fres,up,sb,'{','}');
    process_bracket(structure,fatgraph,fatgraph_full,j,fres,up,sb,'<','>');
   }
   return fatgraph;
}

std::string W_final_pf::get_fatgraph(std::string structure){
    const cand_pos_t n = structure.length();
    std::vector<int> fres(n,-2);
    std::vector<int> up(n,0);
    generate_pt(structure,fres,up,n);

    std::string fatgraph = generate_fatgraph(structure,fres,up,n);
    return fatgraph;
}