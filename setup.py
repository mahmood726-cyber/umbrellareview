from setuptools import setup, find_packages
setup(
    name="umbrella-engine",
    version="0.1.0",
    packages=find_packages(),
    install_requires=["numpy>=1.24", "scipy>=1.10"],
    python_requires=">=3.11",
    entry_points={
        "console_scripts": [
            "umbrella=umbrella.cli:main",
        ],
    },
)
