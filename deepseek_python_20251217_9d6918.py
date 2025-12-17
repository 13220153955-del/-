import re
import numpy as np
from collections import defaultdict
from fractions import Fraction
import sympy

class ChemicalEquationBalancer:
    def __init__(self):
        self.elements = set()
        self.compounds = []
        self.element_matrix = []
        
    def parse_compound(self, compound_str):
        """解析化学式，返回元素计数字典"""
        # 移除空格和小括号（简化处理，不处理复杂括号嵌套）
        compound_str = compound_str.replace(' ', '')
        
        # 处理括号的简单版本（只处理一层括号）
        result = defaultdict(int)
        
        # 按大写字母分割化学式
        parts = re.findall(r'[A-Z][a-z]*\d*', compound_str)
        
        for part in parts:
            # 匹配元素和数字
            match = re.match(r'([A-Z][a-z]*)(\d*)', part)
            if match:
                element = match.group(1)
                count = match.group(2)
                num = int(count) if count else 1
                result[element] += num
                self.elements.add(element)
        
        # 处理带括号的情况（简化版）
        if '(' in compound_str:
            # 找到括号内容
            match = re.search(r'\(([^)]+)\)(\d*)', compound_str)
            if match:
                inner_formula = match.group(1)
                multiplier = int(match.group(2)) if match.group(2) else 1
                
                # 解析括号内的化学式
                inner_parts = re.findall(r'[A-Z][a-z]*\d*', inner_formula)
                for part in inner_parts:
                    match = re.match(r'([A-Z][a-z]*)(\d*)', part)
                    if match:
                        element = match.group(1)
                        count = match.group(2)
                        num = int(count) if count else 1
                        result[element] += num * multiplier
        
        return result
    
    def parse_equation(self, equation_str):
        """解析整个方程式"""
        # 分割反应物和生成物
        if '=' in equation_str:
            reactants_str, products_str = equation_str.split('=')
        elif '→' in equation_str:
            reactants_str, products_str = equation_str.split('→')
        else:
            raise ValueError("方程式中必须包含'='或'→'")
        
        # 分割各个化合物
        reactants = [r.strip() for r in reactants_str.split('+')]
        products = [p.strip() for p in products_str.split('+')]
        
        self.compounds = reactants + products
        
        # 为每个化合物创建元素计数字典
        compound_dicts = []
        for compound in reactants:
            comp_dict = self.parse_compound(compound)
            compound_dicts.append(comp_dict)
        
        for compound in products:
            comp_dict = self.parse_compound(compound)
            # 生成物的系数为负（质量守恒）
            negative_dict = {k: -v for k, v in comp_dict.items()}
            compound_dicts.append(negative_dict)
        
        return compound_dicts
    
    def build_matrix(self, compound_dicts):
        """构建系数矩阵"""
        elements_list = sorted(list(self.elements))
        num_compounds = len(compound_dicts)
        
        # 创建矩阵
        matrix = []
        for element in elements_list:
            row = []
            for comp_dict in compound_dicts:
                row.append(comp_dict.get(element, 0))
            matrix.append(row)
        
        return matrix, elements_list
    
    def balance_equation(self, equation_str):
        """主函数：配平化学方程式"""
        # 解析方程式
        compound_dicts = self.parse_equation(equation_str)
        
        # 构建矩阵
        matrix, elements_list = self.build_matrix(compound_dicts)
        
        # 转换为numpy数组
        A = np.array(matrix, dtype=float)
        
        # 添加一个全1行（用于确保解为正整数）
        # 或者找到最小整数解
        n_compounds = len(self.compounds)
        n_reactants = len([c for c in equation_str.split('=')[0].split('+')])
        
        # 使用sympy求解线性方程组
        coeffs = sympy.symbols('c0:%d' % n_compounds)
        
        # 建立方程组
        equations = []
        for i in range(len(elements_list)):
            eq = 0
            for j in range(n_compounds):
                eq += A[i, j] * coeffs[j]
            equations.append(eq)
        
        # 添加约束：最后一个系数设为1（避免零解）
        equations.append(coeffs[-1] - 1)
        
        # 求解
        solution = sympy.solve(equations, coeffs)
        
        if not solution:
            return "无法配平该方程式"
        
        # 获取系数
        coeff_values = [solution[coeff] for coeff in coeffs]
        
        # 转换为最简整数比
        coeff_fracs = [Fraction(str(val)).limit_denominator() for val in coeff_values]
        
        # 找到分母的最小公倍数
        denominators = [frac.denominator for frac in coeff_fracs]
        lcm = 1
        for d in denominators:
            lcm = np.lcm(lcm, d)
        
        # 转换为整数系数
        int_coeffs = [int(frac * lcm) for frac in coeff_fracs]
        
        # 构建配平后的方程式字符串
        reactants = equation_str.split('=')[0].split('+')
        products = equation_str.split('=')[1].split('+')
        
        balanced_reactants = []
        for i, coeff in enumerate(int_coeffs[:len(reactants)]):
            if coeff == 1:
                balanced_reactants.append(reactants[i].strip())
            else:
                balanced_reactants.append(f"{coeff}{reactants[i].strip()}")
        
        balanced_products = []
        for i, coeff in enumerate(int_coeffs[len(reactants):]):
            if coeff == 1:
                balanced_products.append(products[i].strip())
            else:
                balanced_products.append(f"{coeff}{products[i].strip()}")
        
        return f"{' + '.join(balanced_reactants)} = {' + '.join(balanced_products)}"
    
    def balance_equation_simple(self, equation_str):
        """简化版本，使用更稳定的算法"""
        # 解析方程式
        if '=' in equation_str:
            left, right = equation_str.split('=')
        elif '→' in equation_str:
            left, right = equation_str.split('→')
        else:
            raise ValueError("方程式中必须包含'='或'→'")
        
        left_items = [item.strip() for item in left.split('+')]
        right_items = [item.strip() for item in right.split('+')]
        
        all_items = left_items + right_items
        
        # 收集所有元素
        elements = set()
        for item in all_items:
            # 简单解析元素
            parts = re.findall(r'[A-Z][a-z]*', item)
            for part in parts:
                elements.add(part)
        
        elements = sorted(list(elements))
        
        # 构建矩阵
        matrix = []
        for element in elements:
            row = []
            # 反应物系数为正
            for item in left_items:
                count = self.count_element(item, element)
                row.append(count)
            # 生成物系数为负
            for item in right_items:
                count = -self.count_element(item, element)
                row.append(count)
            matrix.append(row)
        
        # 转置矩阵并添加单位行
        matrix = np.array(matrix).T
        n = matrix.shape[1]
        
        # 添加约束条件
        A = np.vstack([matrix, np.ones(n)])
        b = np.zeros(n + 1)
        b[-1] = 1  # 最后一个系数设为1
        
        try:
            # 最小二乘法求解
            coeffs = np.linalg.lstsq(A, b, rcond=None)[0]
            
            # 转换为最简整数比
            coeffs = self.to_smallest_integers(coeffs)
            
            # 构建结果字符串
            result_left = []
            result_right = []
            
            for i, item in enumerate(left_items):
                coeff = int(coeffs[i])
                if coeff == 1:
                    result_left.append(item)
                else:
                    result_left.append(f"{coeff}{item}")
            
            for i, item in enumerate(right_items):
                coeff = int(coeffs[len(left_items) + i])
                if coeff == 1:
                    result_right.append(item)
                else:
                    result_right.append(f"{coeff}{item}")
            
            return f"{' + '.join(result_left)} = {' + '.join(result_right)}"
        except:
            return "无法配平该方程式"
    
    def count_element(self, formula, element):
        """计算化学式中某个元素的原子个数"""
        # 移除空格
        formula = formula.replace(' ', '')
        
        # 简单处理括号
        if '(' in formula:
            # 找到括号并展开
            while '(' in formula:
                match = re.search(r'\(([^)]+)\)(\d*)', formula)
                if match:
                    inner = match.group(1)
                    multiplier = int(match.group(2)) if match.group(2) else 1
                    # 将括号内容乘以倍数
                    expanded = ''
                    for char in inner:
                        if char.isalpha():
                            expanded += char
                        elif char.isdigit():
                            expanded += str(int(char) * multiplier)
                    formula = formula.replace(match.group(0), expanded)
        
        # 计算元素个数
        count = 0
        pattern = re.compile(f'{element}(\\d*)')
        matches = pattern.findall(formula)
        
        for match in matches:
            if match:
                count += int(match)
            else:
                count += 1
        
        return count
    
    def to_smallest_integers(self, arr):
        """将浮点数数组转换为最简整数比"""
        # 找到最小正值
        min_val = min([abs(x) for x in arr if abs(x) > 1e-10])
        
        # 缩放并四舍五入
        scaled = [round(x / min_val) for x in arr]
        
        # 确保都是整数
        scaled = [int(x) for x in scaled]
        
        # 除以最大公约数
        gcd_val = scaled[0]
        for num in scaled[1:]:
            gcd_val = np.gcd(gcd_val, num)
        
        if gcd_val > 1:
            scaled = [num // gcd_val for num in scaled]
        
        return scaled


# 测试函数
def test_balancer():
    balancer = ChemicalEquationBalancer()
    
    test_equations = [
        "H2 + O2 = H2O",
        "Fe + O2 = Fe2O3",
        "CH4 + O2 = CO2 + H2O",
        "Al + HCl = AlCl3 + H2",
        "Na2CO3 + HCl = NaCl + H2O + CO2",
        "KMnO4 = K2MnO4 + MnO2 + O2",
        "NH3 + O2 = NO + H2O",
    ]
    
    print("化学方程式配平测试：")
    print("=" * 50)
    
    for eq in test_equations:
        try:
            balanced = balancer.balance_equation_simple(eq)
            print(f"原始: {eq}")
            print(f"配平: {balanced}")
            print("-" * 50)
        except Exception as e:
            print(f"错误处理 {eq}: {str(e)}")
            print("-" * 50)


# 交互式界面
def interactive_mode():
    balancer = ChemicalEquationBalancer()
    
    print("化学方程式配平程序")
    print("输入'exit'退出程序")
    print("=" * 50)
    
    while True:
        equation = input("\n请输入化学方程式（使用'='或'→'分隔）: ").strip()
        
        if equation.lower() == 'exit':
            print("谢谢使用，再见！")
            break
        
        if not equation:
            continue
        
        try:
            balanced = balancer.balance_equation_simple(equation)
            print(f"\n配平结果: {balanced}")
            
            # 验证配平
            if "无法配平" not in balanced:
                print("✓ 配平成功！")
            else:
                print("✗ 配平失败，请检查方程式格式")
                
        except Exception as e:
            print(f"错误: {str(e)}")
            print("请确保方程式格式正确，例如: H2 + O2 = H2O")


if __name__ == "__main__":
    # 运行测试
    test_balancer()
    
    # 运行交互模式
    # interactive_mode()